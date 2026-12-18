treatment_levels <- function(trt) {
    if (anyNA(trt) || !is.null(dim(trt))) stop("trt must be a vector without missing values")
    if (is.factor(trt)) levels(droplevels(trt)) else sort(unique(trt))
}

# Binary vectors are P(second level | X). Multi-arm vectors are P(observed arm | X).
# Keep matrices in treatment order until the observed probability is needed.
check_probabilities <- function(pi.x, trt, arms = treatment_levels(trt)) {
    n <- length(trt)
    if (!is.numeric(pi.x) || any(!is.finite(pi.x)) || any(pi.x <= 0 | pi.x >= 1))
        stop("Propensities must be finite and strictly between 0 and 1")
    if (length(dim(pi.x)) == 1L || (is.matrix(pi.x) && ncol(pi.x) == 1L)) pi.x <- as.vector(pi.x)
    if (is.null(dim(pi.x))) {
        if (length(pi.x) == 1L) pi.x <- rep(pi.x, n)
        if (length(pi.x) != n) stop("Expected one propensity per observation")
        return(pi.x)
    }
    if (!is.matrix(pi.x) || nrow(pi.x) != n || ncol(pi.x) != length(arms))
        stop("Expected a propensity matrix with one row per observation and one column per treatment")
    if (is.null(colnames(pi.x))) colnames(pi.x) <- as.character(arms)
    if (!setequal(colnames(pi.x), as.character(arms)))
        stop("Propensity column names must match treatment levels")
    if (any(abs(rowSums(pi.x) - 1) > 1e-7)) stop("Propensity rows must sum to one")
    pi.x[, as.character(arms), drop = FALSE]
}

propensity_vector <- function(p, trt, arms) {
    if (!is.matrix(p)) return(p)
    if (length(arms) == 2L) return(p[, 2L])
    p[cbind(seq_along(trt), match(trt, arms))]
}

empirical_propensity <- function(x, trt, match.id = NULL) {
    arms <- treatment_levels(trt)
    freq <- tabulate(match(trt, arms), nbins = length(arms)) / length(trt)
    matrix(rep(freq, each = length(trt)), nrow = length(trt),
           dimnames = list(NULL, as.character(arms)))
}

#' Inverse probability and generalized overlap weights
#'
#' @param trt Observed treatments. Factor order is respected, otherwise levels are sorted.
#' @param pi.x Probabilities in treatment order, preferably a matrix with named columns.
#' A binary scalar or vector gives the probability of the second arm. For more
#' arms a vector gives observed-arm probabilities and only supports population weighting.
#' @param target Use the full population or tilt toward mutual overlap.
#' @return A list containing raw weights, the target and arm-specific diagnostics.
#' For overlap weighting, \code{target.weights} gives the relative mass of
#' each patient in the overlap population.
#' @details Population weights are 1 / p(A | X). Overlap weights multiply these
#' by the reciprocal sum of inverse probabilities across arms. No normalization
#' by arm is applied. Effective sample size is the squared sum of weights divided
#' by their sum of squares. See \code{\link{covariate.balance}} for comparisons
#' of covariate means.
#' @seealso \link{method_weighting}, \code{\link{create.propensity.function}}
#' and \code{\link{check.overlap}}.
#' @references Li F and Li F (2019). Propensity score weighting for causal
#' inference with multiple treatments. \doi{10.1214/19-AOAS1282}.
#' @examples
#' treatment.weights(c(0, 1, 0, 1), c(.2, .3, .5, .8), "overlap")
#' @export
treatment.weights <- function(trt, pi.x, target = c("population", "overlap")) {
    target <- match.arg(target)
    arms <- treatment_levels(trt)
    if (length(arms) < 2L) stop("At least two treatment levels are required")
    p <- check_probabilities(pi.x, trt, arms)
    e <- propensity_vector(p, trt, arms)
    weights_from_probabilities(trt, arms, p, e, target)
}

# Use the probabilities already validated and ordered by the fitting code.
weights_from_probabilities <- function(trt, arms, p, e, target) {
    if (length(arms) == 2L) {
        if (target == "overlap" && !is.matrix(p)) p <- cbind(1 - e, e)
        e <- ifelse(trt == arms[2L], e, 1 - e)
    }
    w <- 1 / e
    if (target == "overlap") {
        if (!is.matrix(p)) stop("Multi-arm overlap weights require all treatment probabilities")
        denominator <- rowSums(1 / p)
        w <- w / denominator
    }
    if (any(!is.finite(w) | w <= 0)) stop("Invalid treatment weights")
    result <- list(weights = w, target = target, diagnostics = weight_diagnostics(trt, arms, w))
    if (target == "overlap") result$target.weights <- 1 / denominator
    result
}

propensity_design <- function(x, trt, arms, propensity.func, target, match.id) {
    prop.model <- NULL
    prop.spec <- attr(propensity.func, "nuisance")
    if (identical(propensity.func, empirical_propensity)) {
        # Estimate marginal allocation once in each training sample.
        freq <- stats::setNames(tabulate(match(trt, arms), nbins = length(arms)) / length(trt),
                                as.character(arms))
        prop.spec <- attr(create.propensity.function(probabilities = freq), "nuisance")
    }
    if (!is.null(prop.spec)) {
        if (prop.spec$role != "propensity") stop("Expected a propensity learner")
        prop.model <- nuisance_training(prop.spec, x, trt, NULL, match.id)
        pi.x <- prop.model$training
    } else {
        prop.args <- names(formals(propensity.func))
        if (!setequal(prop.args, c("x", "trt")) && !setequal(prop.args, c("x", "trt", "match.id")))
            stop("propensity.func must accept x, trt and optionally match.id")
        pi.x <- if ("match.id" %in% prop.args && !is.null(match.id)) {
            propensity.func(x = x, trt = trt, match.id = match.id)
        } else propensity.func(x = x, trt = trt)
    }

    probabilities <- check_probabilities(pi.x, trt, arms)
    pi.x <- propensity_vector(probabilities, trt, arms)
    weighting <- weights_from_probabilities(trt, arms, probabilities, pi.x, target)
    # Keep the full matrix locally for corrections involving every arm.
    weighting$probabilities <- probabilities
    weighting$pi.x <- pi.x
    weighting$model <- prop.model
    weighting
}
