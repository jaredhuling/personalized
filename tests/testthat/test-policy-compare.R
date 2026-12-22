test_that("comparisons use paired contributions and one reference in the same subgroup", {
    a <- rep(0:1, 12)
    z <- rep(-1:1, each = 8)
    y <- 1:24 + a * z
    rules <- list(all = 1, control = 0, positive = as.integer(z > 0))
    u <- cbind("1" = z + 10, "0" = rep(10, 24))
    keep <- 1:24 > 2
    f <- policy.compare(y, a, rules, .5, u, "control", subgroup = keep)
    diff <- sapply(rules[c(1, 3)], function(d) {
        (d * z + 2 * ((a == d) - (a == 0)) * (y - 10 - a * z))[keep]
    })
    expected <- cov(diff) / sum(keep)
    expect_equal(f$vcov, expected)
    expect_equal(f$comparisons$estimate, unname(colMeans(diff)))
    expect_equal(f$comparisons$std.error, unname(sqrt(diag(expected))))
    expect_equal(f$comparisons$upper, unname(colMeans(diff) + qnorm(.9875) * sqrt(diag(expected))))
    expect_identical(f$index, which(keep))
    expect_true(f$augmented)
    for (label in c("all", "positive")) {
        v <- policy.value(y, a, rules[[label]], .5, u, comparator = 0, subgroup = keep)
        g <- policy.compare(y, a, rules[c("control", label)], .5, u, subgroup = keep)
        expect_equal(g$comparisons$estimate, v$estimate)
        expect_equal(g$comparisons$std.error, v$std.error)
        expect_equal(g$comparisons$lower, unname(v$conf.int[1]))
        expect_equal(g$vcov[1, 1], v$std.error^2)
    }
})

test_that("joint inference sums the two balancing weight covariance components", {
    a <- rep(0:1, 16)
    z <- rep(0:3, each = 8)
    y <- sin(1:32) + a
    u <- cbind("0" = 1 + z, "1" = 2 - z)
    b <- 1 + z
    w <- 1 + 1:32 %% 3
    calls <- 0L
    design <- function(x, trt) {
        calls <<- calls + 1L
        w
    }
    rules <- list(usual = 0, all = 1, upper = as.integer(z >= 2), sparse = as.integer(1:32 <= 2))
    run <- function(inference) policy.compare(y, a, rules, weights = design, newx = cbind(z),
        outcome.mean = u, target.weights = b, inference = inference, adjust = "none")
    cond <- run("conditional")
    pop <- run("population")
    expect_equal(calls, 2L)
    q <- b / sum(b)
    residual <- y - ifelse(a == 1, u[, 2], u[, 1])
    coef <- function(d) {
        r <- numeric(length(y))
        for (j in 0:1) {
            sel <- a == j & d == j
            if (any(sel)) r[sel] <- sum(q[d == j]) * w[sel] / sum(w[sel])
        }
        r
    }
    r <- sapply(rules[2:3], function(d) coef(rep_len(d, 32)) - coef(rep(0, 32)))
    m <- sapply(rules[2:3], function(d) d * (u[, 2] - u[, 1]))
    est <- colSums(q * m + r * residual)
    noise <- crossprod(r * residual)
    covars <- crossprod(q * sweep(m, 2, est))
    expect_equal(cond$vcov[1:2, 1:2], noise)
    expect_equal(pop$vcov[1:2, 1:2], noise + covars)
    expect_equal(pop$comparisons$estimate[1:2], unname(est))
    expect_true(all(is.na(pop$vcov[3, ])))
    expect_match(pop$comparisons$interval.unavailable[3], "one positive")
    expect_true(all(is.na(run("auto")$vcov)))
})

test_that("nuisance fits are shared and omitted intervals cannot be recovered from vcov", {
    a <- rep(0:1, 30)
    id <- rep(1:3, each = 20)
    x <- cbind(z = 1:60)
    rules <- list(control = 0, all = 1, late = as.integer(x[, 1] > 25))
    calls <- 0L
    p <- create.propensity.function(learner = function(x, trt) {
        calls <<- calls + 1L
        function(newx) rep(.5, nrow(newx))
    }, foldid.crossfit = id)
    m <- create.augmentation.function("gaussian", learner = "xgboost", learner.args = list(nrounds = 3))
    f <- policy.compare(sin(1:60), a, rules, p, m, newx = x, inference = "population")
    expect_identical(calls, 3L)
    expect_identical(f$foldid, id)
    expect_true(all(is.finite(f$vcov)))
    expect_equal(unname(diag(f$vcov)), f$comparisons$std.error^2)
    for (args in list(list(match.id = rep(1:30, each = 2)), list(conf.level = NULL))) {
        g <- do.call(policy.compare, c(list(y = 1:60, trt = a, rules = rules, pi.x = .5), args))
        expect_true(all(is.na(g$vcov)))
        expect_true(all(is.na(g$comparisons$std.error)))
    }
    expect_error(policy.compare(1:60, a, unname(rules), .5), "distinct")
    expect_error(policy.compare(1:60, a, list(x = 0, x = 1), .5), "distinct")
    expect_error(policy.compare(1:60, a, rules, .5, reference = "wrong"), "reference")
    rules$late <- structure(list(), class = "subgroup_crossfit")
    expect_error(policy.compare(1:60, a, rules, .5), "fixed rules")
})
