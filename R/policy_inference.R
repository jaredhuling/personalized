# Use a common partition for both nuisance functions, including any
# prespecified partition for a cross-fitted treatment rule.
policy_nuisance <- function(pi.x, outcome.mean, newx, y, trt, arms, match.id, cv) {
    prop <- outcome <- NULL
    if (is.function(pi.x)) {
        prop <- attr(pi.x, "nuisance")
        if (is.null(prop) || prop$role != "propensity" ||
            (!prop$crossfit && is.null(prop$probabilities)))
            stop("Use create.propensity.function() with known probabilities or crossfit = TRUE")
        if (!is.null(prop$probabilities)) {
            p <- known_probabilities(prop$probabilities, arms)
            pi.x <- p[rep(1L, length(trt)), , drop = FALSE]
            prop <- NULL
        }
    }
    if (is.function(outcome.mean)) {
        outcome <- attr(outcome.mean, "nuisance")
        if (is.null(outcome) || outcome$role != "outcome" ||
            !outcome$crossfit || outcome$family == "cox")
            stop("Use create.augmentation.function() with crossfit = TRUE for an uncensored outcome")
    }
    id <- if (length(cv)) cv[[1L]]$foldid
    specs <- Filter(Negate(is.null), list(prop, outcome))
    if (length(specs)) {
        if (is.null(newx)) stop("Cross-fitting requires newx")
        x <- nuisance_x(newx)
        for (spec in specs) {
            if (is.null(spec$foldid)) next
            f <- nuisance_partition(spec$foldid, length(trt), match.id, 2L, "foldid.crossfit")
            if (!is.null(id) && !identical(match(f, unique(f)), match(id, unique(id))))
                stop("Use the same outer folds for nuisance models and rule evaluation")
            if (is.null(id)) id <- f
        }
        if (is.null(id) && length(specs) == 2L && prop$nfolds != outcome$nfolds)
            stop("Use the same nfolds.crossfit for both nuisance models")
        if (!is.null(prop)) {
            prop$foldid <- id
            fit <- nuisance_training(prop, x, trt, NULL, match.id)
            pi.x <- fit$training
            id <- fit$foldid
        }
        if (!is.null(outcome)) {
            outcome$foldid <- id
            fit <- nuisance_training(outcome, x, trt, y, match.id)
            outcome.mean <- predict(fit, type = "response")
            id <- fit$foldid
        }
    }
    u <- policy_outcomes(outcome.mean, newx, trt, arms)
    list(p = pi.x, u = u, foldid = id, estimated.p = !is.null(prop),
         estimated.u = !is.null(outcome))
}

# For a contrast, subtract the coefficients of the two rules before
# squaring. The same patient's residual can contribute to both values.
policy_interval <- function(score, estimate, level, inference, balanced, design, nuisance,
                            cv, matched, diagnostics, r, prediction, residual, comparisons = 1L) {
    n <- length(score)
    reason <- if (length(cv)) {
        "cross-fitted rule"
    } else if (matched) {
        "matched observations"
    } else if (is.null(level)) {
        "interval omitted"
    } else if (inference == "auto" && balanced) {
        "balancing weights"
    } else if (inference == "auto" && nuisance$estimated.p) {
        "estimated assignment probabilities"
    } else if (inference == "auto" && nuisance$estimated.u) {
        "cross-fitted outcome regression"
    } else if (n < 2L) {
        "one observation"
    } else if ((balanced || nuisance$estimated.p) && is.null(residual)) {
        "outcome predictions required"
    } else if (inference == "population" && design$computed.target) {
        "target weights returned by the weight function"
    } else if (balanced && any(diagnostics$target.share > 0 & diagnostics$effective.n <= 1)) {
        "only one positive agreement weight for a recommendation"
    }

    se <- NA_real_
    components <- contributions <- NULL
    if (is.null(reason)) {
        if (balanced) {
            # Conditional on X and A only the residual term varies. For a
            # fixed population tilt also estimate the variance due to X.
            noise <- r * residual
            covariates <- if (inference == "population") design$target * (prediction - estimate)
            # The conditional residual has mean zero given the covariates
            # and assignments. Sum the two covariance components separately.
            contributions <- c(noise, covariates)
            components <- c(residual = sum(noise^2), covariates = sum(covariates^2))
            se <- sqrt(sum(components))
        } else {
            se <- stats::sd(score) / sqrt(n)
            contributions <- (score - estimate) / sqrt(n * (n - 1))
        }
    }
    interval <- policy_limits(estimate, se, level, comparisons, reason)
    interval$variance.components <- components
    interval$contributions <- contributions
    interval
}

policy_limits <- function(estimate, se, level, comparisons, reason = NULL) {
    ci <- c(lower = NA_real_, upper = NA_real_)
    if (is.null(reason)) {
        if (is.finite(se) && se > 0) {
            z <- stats::qnorm((1 - level) / (2 * comparisons), lower.tail = FALSE)
            ci <- estimate + c(lower = -1, upper = 1) * z * se
        } else {
            se <- NA_real_
            reason <- "degenerate scores"
        }
    }
    list(std.error = se, conf.int = ci, interval.unavailable = reason)
}

# Null entries indicate unavailable intervals. A missing comparison does
# not affect the covariance estimates for the remaining comparisons.
policy_covariance <- function(cols, labels) {
    k <- length(labels)
    covariance <- matrix(NA_real_, k, k, dimnames = list(labels, labels))
    ok <- !vapply(cols, is.null, logical(1))
    if (any(ok)) covariance[ok, ok] <- crossprod(do.call(cbind, unname(cols[ok])))
    covariance
}
