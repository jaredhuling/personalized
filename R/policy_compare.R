#' Comparison of treatment rules with a common reference
#'
#' @description Estimates differences in mean outcomes under several fixed
#' treatment rules relative to a common reference rule. All comparisons
#' pertain to the same evaluation population or prespecified subgroup.
#'
#' @inheritParams policy.value
#' @param rules Named list of at least two rules. Each entry is a treatment
#' level, a vector of recommendations in evaluation sample order or a
#' \code{\link{fit.subgroup}} model estimated in an independent sample.
#' @param reference Name of the reference rule. The default is the first rule.
#' @param outcome.mean Optional treatment-specific predictions, an independently
#' fitted outcome regression or a cross-fitting function as in
#' \code{\link{policy.value}}. The same predictions are used for all rules.
#' Omitting this argument specifies unaugmented estimation, including when
#' individual rules contain fitted outcome models.
#' @param conf.level Confidence level for the family of comparisons with
#' Bonferroni adjustment or for each comparison with \code{adjust = "none"}.
#' Use \code{NULL} for point estimates alone.
#' @param adjust With \code{"bonferroni"}, divide the nominal error probability
#' by the number of comparisons with the reference. With \code{"none"},
#' report pointwise intervals.
#'
#' @details For rule \eqn{d_j} and reference rule \eqn{d_0}, the estimand is
#' \eqn{E[Y\{d_j(X)\}-Y\{d_0(X)\}]} in the target population. Positive
#' differences favor rule \eqn{d_j} when larger outcomes are preferable.
#' All rules, cutoffs, subgroup definitions and the reference are specified
#' independently of the evaluation sample. The identification conditions and
#' assumptions for inference in \code{\link{policy.value}} apply to each
#' comparison. The number of rules is fixed.
#'
#' Assignment probabilities and outcome regressions are estimated once per
#' training fold. Balancing weights are computed once for the entire evaluation
#' sample. With assignment probabilities, the covariance estimate is the
#' sample covariance matrix of the paired differences in patient contributions
#' divided by the subgroup size. With augmented balancing weights, we sum
#' cross-products of the weighted residuals for each pair of contrasts.
#' Population inference also includes cross-products of the centered,
#' target-weighted differences in predicted outcomes.
#'
#' @return A list with the following components.
#' \item{comparisons}{Rule, reference, estimated difference, standard error,
#' confidence limits and reason for any omitted interval.}
#' \item{vcov}{Estimated covariance matrix of the differences. Rows and columns
#' for comparisons without an interval are \code{NA}.}
#' \item{values, agreements, diagnostics, balance}{Mean outcomes, agreement
#' counts, diagnostics and optional balance tables by rule.}
#' \item{n, index, target.mass}{Subgroup size, row indices and fraction of
#' target weight in the subgroup.}
#' \item{augmented, foldid}{Indicator of outcome augmentation and fold labels
#' for cross-fitting nuisance models in the evaluation sample.}
#' \item{inference, conf.level, adjust}{Inference method, confidence level
#' and multiplicity adjustment.}
#' @references Dudik M, Langford J and Li L (2011). Doubly robust policy
#' evaluation and learning. \url{https://arxiv.org/abs/1103.4601}.
#'
#' NIST/SEMATECH e-Handbook of Statistical Methods, Section 7.4.7.3.
#' Bonferroni's method.
#' \url{https://www.itl.nist.gov/div898/handbook/prc/section4/prc473.htm}.
#' @section Worked example:
#' Comparisons of several rules in a common evaluation sample.
#' \code{vignette("treatment_rule_evaluation", package = "personalized")}.
#' @seealso \code{\link{policy.value}}, \code{\link{fit.nuisance}} and
#' \code{\link{subgroup.compare}} for comparisons across subgroups.
#' @examples
#' a <- rep(0:1, 6)
#' x <- rep(-1:1, each = 4)
#' y <- c(3, 2, 5, 1, 4, 3, 4, 5, 2, 6, 3, 5)
#' rules <- list(control = 0, all = 1, positive = as.integer(x > 0))
#' result <- policy.compare(y, a, rules, pi.x = 0.5)
#' result$comparisons
#' result$vcov
#' @export
policy.compare <- function(y, trt, rules, pi.x = NULL, outcome.mean = NULL,
                           reference = names(rules)[1L], conf.level = 0.95,
                           newx = NULL, weights = NULL, target.weights = NULL,
                           subgroup = NULL, match.id = NULL, balance = FALSE,
                           inference = c("auto", "population", "conditional"),
                           adjust = c("bonferroni", "none")) {
    inference <- match.arg(inference)
    adjust <- match.arg(adjust)
    labels <- names(rules)
    if (!is.list(rules) || is.data.frame(rules) || length(rules) < 2L || is.null(labels) ||
        anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels))
        stop("Supply a list of at least two rules with distinct, nonempty names")
    if (!is.character(reference) || length(reference) != 1L || !reference %in% labels)
        stop("reference must name one rule")
    if (any(vapply(rules, inherits, logical(1), "subgroup_crossfit")))
        stop("policy.compare requires fixed rules. Use policy.value for cross-fitted rules.")
    ev <- policy_evaluation(y, trt, rules, pi.x, outcome.mean, conf.level, newx, weights,
                            target.weights, subgroup, match.id, balance, inference)
    alternatives <- labels[labels != reference]
    k <- length(alternatives)
    comparisons <- if (adjust == "bonferroni") k else 1L
    cols <- vector("list", k)
    rows <- vector("list", k)
    for (j in seq_len(k)) {
        pair <- policy_contrast(ev, alternatives[j], reference, comparisons)
        ci <- pair$interval
        reason <- ci$interval.unavailable
        if (is.null(reason)) cols[[j]] <- ci$contributions
        rows[[j]] <- data.frame(rule = alternatives[j], reference = reference,
            estimate = pair$estimate, std.error = ci$std.error,
            lower = ci$conf.int[[1L]], upper = ci$conf.int[[2L]],
            interval.unavailable = if (is.null(reason)) NA_character_ else reason,
            stringsAsFactors = FALSE, row.names = NULL)
    }
    covariance <- policy_covariance(cols, alternatives)
    list(comparisons = do.call(rbind, rows), vcov = covariance, values = ev$values,
         agreements = ev$agreements, diagnostics = ev$diagnostics, balance = ev$balance,
         n = length(ev$index), index = ev$index, target.mass = ev$design$mass,
         augmented = !is.null(ev$residual), foldid = ev$nuisance$foldid,
         inference = inference, conf.level = conf.level, adjust = adjust)
}
