#' Evaluate a fixed treatment rule on independent randomized data
#'
#' @description Estimate the population mean outcome under a fixed rule, or its
#' difference from another rule, using inverse probability or augmented inverse
#' probability weighting. Higher values indicate higher outcomes.
#' @param y Finite numeric outcomes from independent evaluation observations.
#' @param trt Treatment received. Factor levels determine arm order, otherwise
#' sorted observed levels are used.
#' @param rule Recommended treatment per observation, e.g. from
#' \code{predict(fit, x.test, type = "trt.group")}, or a single fixed arm.
#' @param pi.x Known assignment probabilities. Use a named matrix with one
#' column per treatment or, for binary trials, a scalar or vector of probabilities
#' for the second arm.
#' @param outcome.mean Optional numeric matrix of predictions on the outcome
#' scale, with columns named by treatment, from a model fitted independently
#' of the evaluation outcomes.
#' @param comparator Optional second fixed rule. Returns rule minus comparator
#' using the same observations for both.
#' @param conf.level Level for the pointwise large-sample normal interval.
#' @details Requires iid evaluation observations, consistency, randomization,
#' positivity and finite nonzero score variance. Fix rules, cutoffs, and outcome
#' models before evaluation. For a rule d the observation score is
#' \eqn{m_d(X) + I(A=d(X))(Y-m_d(X))/p_A(X)}. The default uses zero for m.
#' The standard error is the sample SD of scores (paired differences for a
#' contrast) divided by the square root of sample size. This describes
#' uncertainty conditional on the trained rule. Estimated probabilities,
#' clustered designs, censoring and rule selection on evaluation data require
#' separate arguments. Rare agreements can give poor normal approximations.
#' @return A list containing the estimate, standard error, interval, observation
#' scores and numbers agreeing with each policy. A degenerate score gives
#' missing uncertainty estimates.
#' @seealso \link{personalized_methods}, \code{\link{subgroup.effects}} and
#' \code{\link{validate.subgroup}}.
#' @references Dudik M, Langford J and Li L (2011). Doubly robust policy
#' evaluation and learning, equation (1).
#' \url{https://arxiv.org/abs/1103.4601}.
#' @examples
#' policy.value(c(1, 2, 4, 5, 2, 3), rep(0:1, 3), c(0, 0, 1, 1, 1, 0),
#'              pi.x = 0.5, comparator = 0)
#' @export
policy.value <- function(y, trt, rule, pi.x, outcome.mean = NULL, comparator = NULL,
                         conf.level = 0.95) {
    n <- length(trt)
    arms <- treatment_levels(trt)
    if (!is.numeric(y) || !is.null(dim(y)) || length(y) != n || any(!is.finite(y)) ||
        length(arms) < 2L) stop("Supply finite outcomes and at least two observed treatments")
    if (length(conf.level) != 1L || !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1)
        stop("conf.level must be between zero and one")
    p <- check_probabilities(pi.x, trt, arms)
    if (length(arms) > 2L && !is.matrix(p)) stop("Supply a full assignment probability matrix")
    ipw <- treatment.weights(trt, p)$weights
    if (!is.null(outcome.mean)) {
        if (!is.matrix(outcome.mean) || !is.numeric(outcome.mean) ||
            nrow(outcome.mean) != n || ncol(outcome.mean) != length(arms) ||
            !setequal(colnames(outcome.mean), as.character(arms)) || any(!is.finite(outcome.mean)))
            stop("outcome.mean must have finite predictions in named treatment columns")
    }
    evaluate <- function(d) {
        if (!length(d) %in% c(1L, n) || !all(d %in% arms)) stop("Invalid treatment rule")
        d <- rep_len(as.character(d), n)
        agree <- as.character(trt) == d
        if (!any(agree)) stop("No observations agree with the rule")
        m <- if (is.null(outcome.mean)) 0 else
            outcome.mean[cbind(seq_len(n), match(d, colnames(outcome.mean)))]
        list(score = m + agree * ipw * (y - m), agree = sum(agree))
    }
    value <- evaluate(rule)
    score <- value$score
    agreements <- c(rule = value$agree)
    if (!is.null(comparator)) {
        other <- evaluate(comparator)
        score <- score - other$score
        agreements <- c(agreements, comparator = other$agree)
    }
    if (any(!is.finite(score))) stop("Non-finite policy scores")
    estimate <- mean(score)
    se <- sd(score) / sqrt(n)
    if (se == 0 || !is.finite(se)) se <- NA_real_
    ci <- estimate + c(lower = -1, upper = 1) * stats::qnorm((1 + conf.level) / 2) * se
    list(estimate = estimate, std.error = se, conf.int = ci, conf.level = conf.level,
         scores = score, agreements = agreements)
}
