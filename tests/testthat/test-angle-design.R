test_that("simplex interactions preserve column order, values and names", {
    v <- simplex_vertices(4L)[c(1:4, 2L), , drop = FALSE]
    x <- matrix(1:15, 5L, dimnames = list(letters[1:5], c("w", "a.b", "z")))
    blocks <- function(z, v) {
        do.call(cbind, lapply(seq_len(ncol(v)), function(j) z * v[, j]))
    }
    for (z in list(x, unname(x), x[, 2L, drop = FALSE], x / 3)) {
        expect_identical(angle_blocks(z, v), blocks(z, v))
        expect_identical(angle_design(z, v), blocks(cbind(1, z), v))
        one <- z[3L, , drop = FALSE]
        vertex <- v[3L, , drop = FALSE]
        expect_identical(angle_design(one, vertex), blocks(cbind(1, one), vertex))
    }
    expect_identical(typeof(x), "integer")
})

test_that("batched projections agree with fitting all interaction columns together", {
    set.seed(973)
    for (n in c(263L, 371L)) {
        x <- matrix(rnorm(n * 70L), n)
        x[, 4L] <- x[, 2L]
        x[, 8L] <- 1
        y <- rnorm(n)
        w <- runif(n)
        w[1:7] <- 0
        v <- simplex_vertices(5L)[rep(1:5, length.out = n), , drop = FALSE]
        sw <- sqrt(w / sum(w))
        main <- v * sw
        center <- colMeans(x)
        centered <- sweep(x, 2L, center)
        scale <- sqrt(colSums(centered^2) / (n - 1L))
        scale[scale == 0] <- 1
        scaled <- sweep(centered, 2L, scale, "/")
        interactions <- do.call(cbind, lapply(1:4, function(j) scaled * main[, j]))
        ref <- stats::.lm.fit(main, interactions)
        residual <- stats::.lm.fit(main, y * sw)$residuals
        fit <- angle_problem(x, y, v, w, center)
        expected <- if (n < ncol(interactions)) ref$residuals else crossprod(ref$residuals)
        expect_identical(fit$z, expected)
        expect_identical(fit$scale, scale)
        expect_identical(fit$adjust, ref$coefficients)
        expect_identical(fit$curvature, max(colSums(ref$residuals^2)))
        expect_identical(fit$score, drop(crossprod(ref$residuals, residual)))
    }
})

test_that("angle construction rejects incompatible dimensions before projection", {
    x <- matrix(1, 6, 2)
    v <- simplex_vertices(3L)
    expect_error(.Call(C_angle_design, x, v, TRUE), "Incompatible")
    expect_error(.Call(C_angle_project, x, v, NULL, 1e-7), "Incompatible")
    expect_error(.Call(C_angle_project, x, rbind(v, v), numeric(1), 1e-7), "Invalid")
    expect_error(angle_problem(x, 1:6, x, rep(1, 6)), "not identifiable")
})
