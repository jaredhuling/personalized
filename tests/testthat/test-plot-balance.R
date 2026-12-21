test_that("balance plots display the reported statistics in each treatment and pair", {
    set.seed(330)
    a <- factor(rep(c("A", "B", "C"), each = 15), levels = c("C", "A", "B"))
    x <- cbind(x1 = rnorm(45), x2 = rnorm(45), b = rep(0:1, length.out = 45))
    w <- runif(45)
    d <- covariate.balance(x, a, w, 1:45, formula = ~ poly(x1, 2) + x2 * b,
                           energy = TRUE, kernel = .7)
    for (cmp in c("target", "pairwise")) {
        key <- if (cmp == "target") "by.treatment" else "pairwise"
        for (type in c("covariates", "terms", "energy", "kernel")) {
            p <- plotBalance(d, type, cmp)
            expect_true(inherits(p, "ggplot"))
            expect_silent(ggplot2::ggplot_build(p))
            before <- p$data$value[p$data$stage == "Before"]
            after <- p$data$value[p$data$stage == "After"]
            if (type == "covariates") {
                expect_equal(before, abs(d[[key]]$smd))
                expect_equal(after, abs(d[[key]]$weighted.smd))
            } else {
                expect_equal(before, d[[type]][[key]]$distance)
                expect_equal(after, d[[type]][[key]]$weighted.distance)
            }
        }
    }
    ess <- plotBalance(d, "ess")$data
    expect_equal(ess$value, c(rep(15, 3), d$weight.diagnostics$ess))
    m <- plotBalance(d, "max.weight")$data
    expect_equal(m$value, c(rep(100/15, 3), 100 * d$weight.diagnostics$max / d$weight.diagnostics$total))
    p <- plotBalance(d, top = 2, reference = .15)
    worst <- tapply(abs(d$by.treatment$weighted.smd), d$by.treatment$variable, max)
    expect_setequal(unique(as.character(p$data$item)), names(sort(worst, decreasing = TRUE))[1:2])
    expect_equal(unique(ggplot2::ggplot_build(p)$data[[3]]$xintercept), .15)
})

test_that("multiple weighting designs retain input order and use each treatment's ESS", {
    x <- cbind(x1 = c(-1, -1, 1, -1, 1, 1), x2 = 1:6)
    a <- rep(0:1, each = 3)
    d <- covariate.balance(x, a)
    e <- covariate.balance(x, a, c(1, 1, 2, 2, 1, 1))
    both <- list(Original = d, Adjusted = e)
    for (type in c("covariates", "ess", "max.weight", "tradeoff"))
        expect_silent(ggplot2::ggplot_build(plotBalance(both, type)))
    p <- plotBalance(both, "tradeoff", connect = TRUE)
    expect_identical(levels(p$data$analysis), names(both))
    expect_equal(p$data$ess, c(3, 3, 8/3, 8/3))
    expect_equal(p$data$difference, unlist(lapply(both, function(b)
        tapply(abs(b$by.treatment$weighted.smd), b$by.treatment$treatment, max)), use.names = FALSE))
    expect_equal(length(unique(ggplot2::ggplot_build(p)$data[[1]]$group)), 2L)
    other <- covariate.balance(x, a, target.weights = 1:6)
    expect_error(plotBalance(list(one = d, two = other), "tradeoff", connect = TRUE),
                 "common sample")
    expect_error(plotBalance(d, "terms"), "score")
    expect_error(plotBalance(d, "energy"), "energy = TRUE")
    expect_error(plotBalance(d, "ess", "pairwise"), "target")
    expect_error(plotBalance(d, reference = -1), "reference")
    expect_error(plotBalance(d, top = 1.2), "top")
    expect_error(plotBalance(d, connect = TRUE), "tradeoff")
    expect_error(plotBalance(list(d, e)), "named")
    expect_error(plotBalance(list(first = d, second = 4)), "Each entry")
})

test_that("fitted models and recommendation groups use the stored weights", {
    set.seed(775)
    x <- cbind(x1 = rnorm(120), x2 = rnorm(120))
    a <- rep(1:3, 40)
    y <- (a - 2) * x[, 1] + rnorm(120)
    calls <- 0
    design <- function(x, trt) {
        calls <<- calls + 1
        seq_len(nrow(x))
    }
    f <- fit.subgroup(x, y, a, weights = design, loss = "sq_loss_group_angle", lambda = .03,
                      score.formula = ~ splines::ns(x1, 3) + x2)
    expect_equal(plotBalance(f, "terms")$data,
                 plotBalance(covariate.balance(f, score = TRUE), "terms")$data)
    expect_equal(plotBalance(f, "kernel")$data,
                 plotBalance(covariate.balance(f, kernel = TRUE), "kernel")$data)
    f$recommended.trts <- rep(c(1, 3), 60)
    b <- covariate.balance(f, subgroup = "recommended")
    expect_warning(p <- plotBalance(b), "Omitting.*2")
    expect_equal(levels(p$data$analysis), c("1", "3"))
    expect_equal(calls, 1)
    one <- covariate.balance(x, a, subgroup = a == 1)
    expect_true(anyNA(plotBalance(one, "max.weight")$data$value))
    expect_true(anyNA(plotBalance(one)$data$value))
    expect_silent(ggplot2::ggplot_build(plotBalance(one)))
    expect_error(plotBalance(covariate.balance(x * 0, a), "tradeoff"), "No defined")
})
