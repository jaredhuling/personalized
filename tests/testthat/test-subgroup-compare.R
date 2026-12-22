test_that("covariance accounts for overlapping, nested and disjoint subgroups", {
    a <- rep(0:1, 18)
    x <- rep(1:6, each = 6)
    y <- sin(1:36) + x * a
    g <- cbind(lo = x <= 3, mid = x %in% 2:5, hi = x > 3, all = TRUE)
    m <- cbind("1" = x, "0" = rep(0, 36))
    result <- subgroup.compare(y, a, g, pi.x = .4, outcome.mean = m, reference = "mid")
    d <- x + (a / .4 - (1 - a) / .6) * (y - a * x)
    means <- colSums(g * d) / colSums(g)
    size <- colSums(g)
    v <- matrix(0, 4, 4, dimnames = list(names(size), names(size)))
    for (i in 1:4) for (j in 1:4) {
        both <- g[, i] & g[, j]
        v[i, j] <- sum((d[both] - means[i]) * (d[both] - means[j])) /
            sqrt(size[i] * (size[i] - 1) * size[j] * (size[j] - 1))
    }
    diff <- diag(4)[-2, ]
    diff[, 2] <- -1
    expected <- diff %*% v %*% t(diff)
    expect_equal(result$effect.vcov, v)
    expect_equal(result$effect.vcov["lo", "hi"], 0)
    expect_equal(result$overlap, crossprod(g))
    expect_identical(result$effects$subgroup, colnames(g))
    expect_equal(result$effects$estimate, unname(means))
    expect_equal(result$effects$target.mass, unname(size) / 36)
    expect_equal(result$effects$upper, unname(means + qnorm(.975) * sqrt(diag(v))))
    expect_equal(result$comparisons$estimate, drop(diff %*% means))
    expect_equal(result$comparisons$std.error, sqrt(diag(expected)))
    expect_equal(result$comparisons$lower, drop(diff %*% means) - qnorm(1 - .05 / 6) * sqrt(diag(expected)))
    expect_equal(unname(result$vcov), expected)
    expect_identical(colnames(result$vcov), c("lo", "hi", "all"))
    for (j in 1:4) {
        f <- policy.value(y, a, 1, .4, m, comparator = 0, subgroup = g[, j])
        expect_identical(result$effects$estimate[j], f$estimate)
        expect_identical(result$effects$std.error[j], f$std.error)
    }
    reverse <- subgroup.compare(y, a, as.data.frame(g), 0, 1, .4, m, "mid", adjust = "none")
    expect_equal(reverse$comparisons$estimate, -result$comparisons$estimate)
    expect_equal(reverse$vcov, result$vcov)
    expect_equal(reverse$comparisons$upper, -drop(diff %*% means) + qnorm(.975) * sqrt(diag(expected)))
})

test_that("subgroup effects retain the same two treatments with multicategory treatment", {
    a <- factor(rep(c("B", "A", "C"), 24), levels = c("C", "A", "B"))
    z <- factor(rep(c("young", "old"), each = 36), levels = c("old", "young", "unused"))
    y <- 1:72
    p <- matrix(c(.4, .35, .25), 72, 3, byrow = TRUE, dimnames = list(NULL, c("A", "B", "C")))
    fit <- subgroup.compare(y, a, z, "C", "A", pi.x = p)
    d <- y * ((a == "C") / .25 - (a == "A") / .4)
    expect_equal(fit$effects$estimate, c(mean(d[z == "old"]), mean(d[z == "young"])))
    expect_equal(fit$reference, "old")
    expect_equal(fit$effect.vcov[1, 2], 0)
    expect_equal(fit$comparisons$std.error, sqrt(sum(fit$effects$std.error^2)))
    expect_error(subgroup.compare(y, a, z, pi.x = p), "two distinct")
    expect_error(subgroup.compare(y, a, z, "B", "B", pi.x = p), "two distinct")
})

test_that("balancing weights and nuisance predictions are shared by all subgroups", {
    a <- rep(0:1, 24)
    z <- rep(1:6, each = 8)
    x <- cbind(z = z)
    y <- z * a + cos(1:48)
    w <- 1 + (1:48) %% 3
    b <- 1 + z
    id <- rep(1:3, each = 16)
    g <- list(lower = z <= 4, upper = z > 2)
    calls <- fits <- 0L
    design <- function(x, trt) {
        calls <<- calls + 1L
        expect_equal(length(trt), 48L)
        w
    }
    m <- create.augmentation.function("gaussian", foldid.crossfit = id,
        learner = function(x, trt, y) {
            fits <<- fits + 1L
            expect_equal(nrow(x), 32L)
            function(newx) cbind("0" = 0, "1" = newx[, 1])
        })
    run <- function(method) subgroup.compare(y, a, g, newx = x, weights = design, target.weights = b,
                                            outcome.mean = m, inference = method)
    pop <- run("population")
    cond <- run("conditional")
    expect_equal(calls, 2L)
    expect_equal(fits, 6L)
    expect_identical(pop$foldid, id)
    expect_true(pop$augmented)
    noise <- covariates <- matrix(0, 48, 2)
    for (j in 1:2) {
        q <- b * g[[j]] / sum(b[g[[j]]])
        w1 <- w * g[[j]] * a
        w0 <- w * g[[j]] * (1 - a)
        noise[, j] <- (w1 / sum(w1) - w0 / sum(w0)) * (y - a * z)
        est <- sum(noise[, j] + q * z)
        expect_equal(pop$effects$estimate[j], est)
        covariates[, j] <- q * (z - est)
    }
    expect_equal(unname(cond$effect.vcov), crossprod(noise))
    expect_equal(unname(pop$effect.vcov), crossprod(noise) + crossprod(covariates))
    expect_equal(pop$vcov[1, 1], sum((noise[, 1] - noise[, 2])^2 + (covariates[, 1] - covariates[, 2])^2))
    expect_true(all(is.na(run("auto")$vcov)))
    no.mass <- as.numeric(z > 4)
    expect_error(subgroup.compare(y, a, g, weights = w, target.weights = no.mass), "zero target")
})

test_that("shared nuisance folds and interval restrictions apply to subgroup differences", {
    a <- rep(0:1, 30)
    x <- cbind(z = 1:60)
    y <- cos(x[, 1])
    g <- list(all = rep(TRUE, 60), small = 1:60 < 6, same = rep(TRUE, 60), large = 1:60 > 30)
    id <- rep(1:3, each = 20)
    calls <- 0L
    p <- create.propensity.function(foldid.crossfit = id, learner = function(x, trt) {
        calls <<- calls + 1L
        function(newx) rep(.5, nrow(newx))
    })
    m <- create.augmentation.function("gaussian", learner = "xgboost", learner.args = list(nrounds = 3))
    f <- subgroup.compare(y, a, g, pi.x = p, outcome.mean = m, newx = x, inference = "population")
    expect_identical(f$foldid, id)
    expect_identical(calls, 3L)
    expect_true(all(is.finite(f$effect.vcov)))
    expect_true(all(is.na(f$vcov["same", ])))
    expect_equal(f$comparisons$estimate[2], 0)
    expect_match(f$comparisons$interval.unavailable[2], "degenerate")
    expect_true(is.finite(f$vcov["small", "large"]))
    for (extra in list(list(match.id = rep(1:30, each = 2)), list(conf.level = NULL))) {
        r <- do.call(subgroup.compare, c(list(y = y, trt = a, subgroups = g, pi.x = .5), extra))
        expect_true(all(is.na(r$vcov)))
        expect_true(all(is.na(r$effect.vcov)))
        expect_true(all(is.finite(r$comparisons$estimate)))
    }
    g$small <- 1:60 <= 2
    r <- subgroup.compare(y, a, g, weights = rep(1, 60), outcome.mean = cbind("0" = y * 0, "1" = y * 0),
                          inference = "conditional")
    expect_match(r$comparisons$interval.unavailable[1], "one positive")
    expect_true(is.finite(r$vcov["large", "large"]))
    expect_true(all(is.na(r$vcov["small", ])))
})

test_that("invalid subgroup definitions and unsupported comparisons are identified", {
    a <- rep(0:1, 5)
    g <- rep(TRUE, 10)
    f <- function(x, ...) subgroup.compare(1:10, a, x, pi.x = .5, ...)
    expect_error(f(list(g, g)), "names")
    expect_error(f(list(x = g, x = g)), "distinct")
    expect_error(f(list(x = g, y = !g)), "nonempty")
    expect_error(f(list(x = g, y = g[1:5])), "logical")
    expect_error(f(list(x = g, y = replace(g, 1, NA))), "missing")
    expect_error(f(list(x = g, y = a)), "logical")
    expect_error(f(list(x = g, y = g), reference = "z"), "reference")
    expect_error(f(list(x = g, y = a == 0)), "Subgroup 'y'.*treatment 1")
})
