#' Estimation of the value of a treatment rule
#'
#' @description Estimates the mean outcome under a treatment rule or the
#' difference in means under two rules. The target population can be restricted
#' to a prespecified subgroup. For a comparison we subtract the value of
#' \code{comparator} from that of \code{rule}, regardless of whether larger
#' or smaller outcomes are preferable.
#'
#' @param y Vector of finite numeric outcomes in the evaluation sample.
#' @param trt Treatments received. The order is given by the observed factor
#' levels or, for other vectors, the sorted values.
#' @param rule A single treatment, a vector of recommendations in evaluation
#' sample order, a \code{\link{fit.subgroup}} model estimated in an independent
#' sample, or the complete result of \code{\link{crossfit.subgroup}}.
#' @param pi.x Assignment probabilities in the evaluation sample. For two
#' treatments a scalar or vector refers to the second treatment level. For
#' any number of treatments a matrix has one column per treatment, preferably
#' named by treatment. Alternatively, supply a function from
#' \code{\link{create.propensity.function}} with known probabilities or
#' \code{crossfit = TRUE}. Supply exactly one of \code{pi.x} and \code{weights}.
#' @param outcome.mean Predictions on the outcome scale, with one row per
#' patient and one column named for each treatment. Alternatively, an
#' independently fitted outcome regression from \code{\link{fit.nuisance}}
#' or a function from \code{\link{create.augmentation.function}} for
#' cross-fitting in the evaluation sample. By default we use the outcome
#' regression from \code{rule} if available. Explicit \code{NULL} omits
#' augmentation. Both rules use the same predictions.
#' @param comparator Optional comparison rule in the same form as \code{rule}.
#' Two cross-fitted rules must use the same outer folds.
#' @param conf.level Confidence level for a pointwise normal interval.
#' Use \code{NULL} for point estimation only.
#' @param newx Evaluation covariate matrix in training order. Required for a
#' fitted rule, nuisance model fitting or prediction, a balancing weight
#' function or balance assessment.
#' @param weights Nonnegative balancing weights for the observed treatments
#' or a function of \code{x} and \code{trt} returning these weights. The
#' function receives the full evaluation covariate matrix \code{newx} and
#' treatment assignments once. Weight construction must exclude outcomes.
#' The function may also accept \code{match.id} and \code{target.weights}
#' and return a list as in \code{\link{fit.subgroup}}.
#' @param target.weights Nonnegative weights specifying the target distribution
#' of covariates when using \code{weights}. The default assigns equal mass to
#' all patients. Each treatment group should be balanced to this same target.
#' @param subgroup Logical indicator of membership in a prespecified subgroup
#' defined by baseline covariates. By default all patients are included.
#' @param match.id Matched set identifiers for cross-fitting an outcome
#' regression in the evaluation sample or for the weight function. Members
#' of a set remain together during cross-fitting.
#' @param balance With \code{TRUE}, use \code{cobalt::bal.tab()} to assess
#' balance within each recommendation group. Alternatively, supply a named
#' list of options for \code{stats}, \code{thresholds}, \code{binary},
#' \code{continuous}, \code{abs}, \code{int} or \code{poly}.
#' @param inference With \code{"auto"}, report an interval for a fixed rule
#' with known assignment probabilities and any outcome regression fitted
#' independently of the evaluation data. We treat numeric \code{pi.x} as
#' known and supplied outcome predictions as independent in this case.
#' With \code{"population"}, allow cross-fitted nuisance estimates or
#' augmented balancing weights under the conditions below.
#' With \code{"conditional"}, use augmented balancing weights for the
#' target distribution of the observed covariates, conditioning on the
#' evaluation covariates and assignments.
#'
#' @details For a fixed rule \eqn{d}, the estimand is the mean potential
#' outcome under treatment \eqn{d(X)} in the target population. Identification
#' requires consistency, conditional exchangeability and positivity.
#' The rule and any cutoff are fixed before evaluation.
#'
#' With \code{pi.x}, we average
#' \eqn{m_{d(X)}(X) + I\{A=d(X)\}\{Y-m_A(X)\}/p_A(X)}
#' among subgroup members, where \eqn{m_a} is the outcome prediction for
#' treatment \eqn{a} and \eqn{p_a} is its assignment probability. Without
#' augmentation we set \eqn{m_a=0}. See Dudik et al. (2011), equation (1).
#'
#' @section Balancing weights:
#' For a fixed rule we first average the predicted outcome under the rule
#' using the target weights within the subgroup. For each recommended
#' treatment we then compute a weighted mean residual among patients in the
#' subgroup who received the recommended treatment. We average these
#' residual means using the target fraction for each recommendation.
#' For each recommendation with positive target mass, the total weight
#' among patients who received the recommended treatment must be positive.
#' Multiplying the balancing weights in one treatment arm by a
#' positive constant leaves the estimate unchanged.
#'
#' The normalization is specific to each recommendation. The weighted
#' covariate distribution among patients receiving each recommendation
#' should represent that of the corresponding target group. Balance in the
#' full sample alone need not imply this condition. See Kallus (2018),
#' Section 2.1, for the general weighted residual estimator.
#'
#' @section Balance within recommendation groups:
#' Among the patients for whom the rule recommends treatment \eqn{a},
#' we compare those who received \eqn{a} with the entire recommendation
#' group. Both groups are restricted to the specified subgroup.
#' In each \code{cobalt} table, group 0 is the target and group 1 comprises
#' patients who received the recommended treatment. A patient in group 1
#' also contributes to group 0. We use the same target weights before and
#' after weighting group 1. By default, differences in continuous covariate
#' means are standardized using the target standard deviation and differences
#' in proportions are on the original scale. See Greifer (2026).
#'
#' @section Cross-fitting:
#' When we estimate both assignment probabilities and outcome means in the
#' evaluation sample, the two models use the same folds. A partition supplied
#' to either helper applies to both. Otherwise, the numbers of folds must
#' agree. With a cross-fitted rule we use its outer folds.
#' Supplying an outcome regression function estimates the treatment-specific
#' means on the other folds of the evaluation sample. The balancing weights
#' remain fixed throughout. For \code{rule = crossfit.subgroup(fit)}, supply
#' \code{pi.x} and the observations in the original order. We pool the
#' predictions for the omitted folds, giving each fold weight proportional
#' to its number of subgroup members. The estimand pertains to the rules
#' estimated on the respective training samples. See Montoya et al. (2023),
#' Section 2.2, for the distinction between targets.
#'
#' @section Inference:
#' Intervals apply to rules specified in advance or estimated independently
#' of the evaluation data. We assume independent, identically distributed
#' patients, adequate overlap and finite, nonzero asymptotic variance. For
#' matched observations and rules cross-fitted in the evaluation sample we
#' report point estimates only. We give a warning if \code{newx} and \code{trt}
#' are the training data of a fitted rule. Other overlap between the
#' training and evaluation samples is not detected.
#'
#' With assignment probabilities, we divide the sample standard deviation
#' of the contributions by the square root of the subgroup size. For two
#' rules we use paired differences. With estimated probabilities,
#' population inference requires outcome predictions, consistent nuisance
#' estimates and a product of their root mean squared errors of smaller
#' order than the inverse square root of the sample size. See Narita et al.
#' (2021), Section 3.2. Use \code{conf.level = NULL} if externally supplied
#' estimates do not meet the conditions for inference.
#'
#' With balancing weights, both intervals require consistent outcome
#' predictions, sufficiently dispersed weights and negligible imbalance
#' in the outcome prediction errors within recommendation groups. For
#' conditional inference we sum squared residuals multiplied by squared
#' residual coefficients. For two rules we first subtract their coefficients.
#' For population inference we also estimate the variance due to sampling
#' the covariates. The target weights must be equal or given by a prespecified
#' function of the covariates supplied as a vector to \code{target.weights}.
#' We omit population intervals for targets returned by the weight function.
#' A recommendation with a single positive agreement weight precludes
#' these intervals. A balance table alone cannot establish the conditions
#' for inference.
#' See \code{vignette("treatment_rule_evaluation", package = "personalized")} for the formulas,
#' assumptions and relation to Athey et al. (2018).
#'
#' @return A list with the following components.
#' \item{estimate, values}{The requested contrast or value and the estimated
#' mean under each rule.}
#' \item{std.error, conf.int, conf.level, interval.unavailable}{Standard error,
#' confidence limits, requested level and reason for omitting an interval
#' (\code{NULL} when reported). Unavailable estimates of uncertainty are
#' \code{NA}.}
#' \item{n, index, target.mass}{Subgroup size, row indices and fraction of
#' total target weight in the subgroup.}
#' \item{scores}{Individual contributions in subgroup order, scaled so their
#' mean equals \code{estimate}. With balancing weights these contributions
#' depend on the full sample.}
#' \item{augmented}{Indicator of outcome regression augmentation.}
#' \item{agreements, diagnostics}{Agreement counts by rule and a table by
#' rule and recommended treatment. The table includes counts, target shares,
#' sums of unnormalized agreement weights and effective sample sizes among
#' patients who received the recommendation.}
#' \item{balance}{When requested, lists indexed by \code{rule} or
#' \code{comparator}, then by treatment label. Entries are \code{bal.tab}
#' objects suitable for \code{cobalt::love.plot()}. The entry for a
#' treatment is \code{NULL} if fewer than two patients in group 0 have
#' positive target weights or fewer than two patients in group 1 have
#' positive analysis weights.}
#' \item{residual.weights}{Coefficient of each observed outcome residual in
#' the estimate or difference, in subgroup order.}
#' \item{inference, variance.components}{Requested inference option and, for
#' augmented balancing weight intervals, variance estimates for the residual
#' and covariate terms. The latter is zero for conditional inference.}
#' \item{foldid}{Fold indicators in the original sample order when
#' cross-fitting in the evaluation sample.}
#' @seealso \code{\link{policy.compare}} for comparisons with a common
#' reference, \code{\link{subgroup.compare}} for comparisons across
#' subgroups, \link{personalized_methods}, \code{\link{subgroup.effects}},
#' \code{\link{covariate.balance}}, \code{\link{validate.subgroup}}.
#' @references Dudik M, Langford J and Li L (2011). Doubly robust policy
#' evaluation and learning. \url{https://arxiv.org/abs/1103.4601}.
#'
#' Kallus N (2018). Balanced policy evaluation and learning.
#' \url{https://proceedings.neurips.cc/paper/2018/hash/6616758da438b02b8d360ad83a5b3d77-Abstract.html}.
#'
#' Montoya LM, van der Laan MJ, Skeem JL and Petersen ML (2023).
#' Estimators for the value of the optimal dynamic treatment rule with
#' application to criminal justice interventions. \doi{10.1515/ijb-2020-0128}.
#'
#' Narita Y, Yasui S and Yata K (2021). Debiased off-policy evaluation
#' for recommendation systems. \doi{10.1145/3460231.3474231}.
#'
#' Athey S, Imbens GW and Wager S (2018). Approximate residual balancing.
#' \doi{10.1111/rssb.12268}.
#'
#' Greifer N (2026). cobalt: Covariate balance tables and plots.
#' \doi{10.32614/CRAN.package.cobalt}.
#' @examples
#' y <- c(1, 2, 4, 5, 2, 3)
#' a <- rep(0:1, 3)
#' d <- c(0, 1, 0, 0, 1, 1)
#' policy.value(y, a, d, pi.x = 0.5, comparator = 0)$conf.int
#' u <- cbind("0" = rep(2, 6), "1" = rep(3, 6))
#' policy.value(y, a, d, weights = c(2, 1, 1, 3, 1, 1),
#'              outcome.mean = u, comparator = 0)$diagnostics
#' if (requireNamespace("cobalt", quietly = TRUE)) {
#'     v <- policy.value(y, a, d, pi.x = 0.5, newx = cbind(z = 1:6),
#'                       balance = TRUE)
#'     v$balance$rule[["1"]]
#' }
#' @export
policy.value <- function(y, trt, rule, pi.x = NULL, outcome.mean = NULL, comparator = NULL,
                         conf.level = 0.95, newx = NULL, weights = NULL, target.weights = NULL,
                         subgroup = NULL, match.id = NULL, balance = FALSE,
                         inference = c("auto", "population", "conditional")) {
    rules <- list(rule = rule)
    if (!is.null(comparator)) rules$comparator <- comparator
    inference <- match.arg(inference)
    use.saved <- missing(outcome.mean)
    ev <- policy_evaluation(y, trt, rules, pi.x,
                            if (use.saved) policy_saved_means(rule, newx) else outcome.mean,
                            conf.level, newx, weights, target.weights, subgroup, match.id,
                            balance, inference)
    pair <- policy_contrast(ev, "rule", if (!is.null(comparator)) "comparator")
    interval <- pair$interval
    list(estimate = pair$estimate, std.error = interval$std.error, conf.int = interval$conf.int,
         conf.level = conf.level, scores = pair$score, agreements = ev$agreements, values = ev$values,
         diagnostics = ev$diagnostics, n = length(ev$index), index = ev$index, target.mass = ev$design$mass,
         augmented = !is.null(ev$residual), interval.unavailable = interval$interval.unavailable,
         inference = inference, variance.components = interval$variance.components,
         residual.weights = pair$r, foldid = ev$nuisance$foldid, balance = ev$balance)
}

# A single evaluation sample, target and set of nuisance predictions for all rules.
policy_evaluation <- function(y, trt, rules, pi.x, outcome.mean, conf.level, newx, weights,
                              target.weights, subgroup, match.id, balance, inference) {
    n <- length(trt)
    if (is.null(subgroup)) subgroup <- rep(TRUE, n)
    if (!is.logical(subgroup) || !is.null(dim(subgroup)) || length(subgroup) != n ||
        anyNA(subgroup) || !any(subgroup)) stop("Supply a nonempty logical subgroup indicator")
    inputs <- policy_inputs(y, trt, rules, pi.x, outcome.mean, conf.level, newx, weights,
                            target.weights, match.id, inference)
    policy_subset(inputs, which(subgroup), balance)
}

policy_inputs <- function(y, trt, rules, pi.x, outcome.mean, conf.level, newx, weights,
                          target.weights, match.id, inference) {
    if (inference == "conditional" && is.null(weights))
        stop("Conditional inference requires balancing weights")
    n <- length(trt)
    arms <- treatment_levels(trt)
    if (!is.numeric(y) || !is.null(dim(y)) || length(y) != n || any(!is.finite(y)) ||
        length(arms) < 2L) stop("Supply finite outcomes and at least two observed treatments")
    if (!is.null(conf.level) && (!is.numeric(conf.level) || length(conf.level) != 1L ||
        !is.finite(conf.level) || conf.level <= 0 || conf.level >= 1))
        stop("conf.level must be NULL or between zero and one")
    if (is.null(pi.x) == is.null(weights))
        stop("Supply exactly one of pi.x and weights")
    if (!is.null(target.weights) && is.null(weights))
        stop("target.weights requires balancing weights")
    if (!is.null(newx) && (length(dim(newx)) != 2L || nrow(newx) != n))
        stop("Supply one row of newx per evaluation observation")
    if (!is.null(match.id) && (length(match.id) != n || anyNA(match.id) || !is.null(dim(match.id))))
        stop("Supply one match.id per evaluation observation")
    d <- lapply(rules, policy_recommendations, newx = newx, trt = trt, arms = arms)
    cv <- rules[vapply(rules, inherits, logical(1), "subgroup_crossfit")]
    if (length(cv) == 2L && !identical(cv[[1L]]$foldid, cv[[2L]]$foldid))
        stop("Use the same outer folds for both rules")
    if (length(cv) && !is.null(weights))
        stop("Evaluation with balancing weights requires a fixed rule")

    # Construct balancing weights before any outcome estimation. Only
    # propensity scores are predictions from the other folds.
    balanced <- !is.null(weights)
    if (balanced)
        design <- policy_design(NULL, weights, target.weights, newx, trt, arms, match.id)
    nuisance <- policy_nuisance(pi.x, outcome.mean, newx, y, trt, arms, match.id, cv)
    if (!balanced)
        design <- policy_design(nuisance$p, NULL, NULL, newx, trt, arms, match.id)
    list(y = y, trt = trt, arms = arms, d = d, cv = cv, newx = newx, balanced = balanced,
         design = design, nuisance = nuisance, conf.level = conf.level, inference = inference,
         matched = !is.null(match.id))
}

# Normalize the target and agreement weights within each subgroup. The
# assignment and outcome models always use the full evaluation sample.
policy_subset <- function(inputs, idx, balance) {
    size <- length(idx)
    arms <- inputs$arms
    d <- inputs$d
    raw <- inputs$design
    denominator <- sum(raw$target[idx])
    if (denominator <= 0) stop("The subgroup has zero target weight")
    design <- list(weights = raw$weights[idx], target = raw$target[idx] / denominator,
                   mass = denominator / raw$total, computed.target = raw$computed.target)
    u <- inputs$nuisance$u
    if (!is.null(u)) u <- u[idx, , drop = FALSE]
    received <- as.character(inputs$trt[idx])
    y <- inputs$y[idx]
    scores <- lapply(d, function(rec) {
        policy_scores(y, received, rec[idx], as.character(arms),
                      design$weights, design$target, u, inputs$balanced)
    })
    values <- vapply(scores, function(z) mean(z$score), numeric(1))
    agreements <- vapply(scores, function(z) sum(z$diagnostics$agreements), integer(1))
    diagnostics <- do.call(rbind, lapply(names(scores), function(nm)
        data.frame(rule = nm, scores[[nm]]$diagnostics, stringsAsFactors = FALSE)))
    residual <- if (!is.null(u)) y - u[cbind(seq_len(size), match(received, colnames(u)))]
    tables <- policy_balance(balance, inputs$newx, idx, as.character(inputs$trt), d, arms, design)
    list(scores = scores, values = values, agreements = agreements, diagnostics = diagnostics,
         index = idx, design = design, nuisance = inputs$nuisance, residual = residual, balance = tables,
         conf.level = inputs$conf.level, inference = inputs$inference, balanced = inputs$balanced,
         cv = inputs$cv, matched = inputs$matched)
}

policy_contrast <- function(ev, rule, comparator = NULL, comparisons = 1L) {
    first <- ev$scores[[rule]]
    score <- first$score
    r <- first$r
    prediction <- first$prediction
    if (!is.null(comparator)) {
        second <- ev$scores[[comparator]]
        score <- score - second$score
        r <- r - second$r
        prediction <- prediction - second$prediction
    }
    if (any(!is.finite(score))) stop("Non-finite policy scores")
    estimate <- mean(score)
    diagnostics <- ev$diagnostics[ev$diagnostics$rule %in% c(rule, comparator), , drop = FALSE]
    interval <- policy_interval(score, estimate, ev$conf.level, ev$inference, ev$balanced,
                                ev$design, ev$nuisance, ev$cv, ev$matched, diagnostics,
                                r, prediction, ev$residual, comparisons)
    list(estimate = estimate, score = score, r = r, interval = interval)
}

# A balancing weight belongs to an evaluation observation. We compute the
# design once and retain it across both rules and all outcome model fits.
policy_design <- function(pi.x, weights, target.weights, newx, trt, arms, match.id) {
    n <- length(trt)
    computed <- FALSE
    if (is.null(weights)) {
        p <- check_probabilities(pi.x, trt, arms)
        if (length(arms) > 2L && !is.matrix(p)) stop("Supply a full assignment probability matrix")
        w <- treatment.weights(trt, p)$weights
        target <- rep(1, n)
    } else {
        design <- balance_design(newx, trt, weights, target.weights, match.id)
        w <- design$weights
        target <- design$target.weights
        computed <- is.null(target.weights) && design$target == "specified"
    }
    list(weights = w, target = target, total = sum(target), computed.target = computed)
}

policy_saved_means <- function(rule, newx) {
    if (inherits(rule, "subgroup_crossfit")) return(rule$outcome.mean)
    if (inherits(rule, "subgroup_fitted")) {
        fit <- rule$nuisance$outcome
        if (!is.null(fit) && fit$family != "cox") return(predict(fit, newx))
    }
    NULL
}

policy_outcomes <- function(outcome.mean, newx, trt, arms) {
    n <- length(trt)
    if (inherits(outcome.mean, "nuisance_fitted")) {
        if (outcome.mean$role != "outcome" || outcome.mean$family == "cox" || is.null(newx))
            stop("Supply newx and an independently fitted outcome regression for an uncensored outcome")
        outcome.mean <- predict(outcome.mean, newx, type = "response")
    }

    if (!is.null(outcome.mean) &&
        (!is.matrix(outcome.mean) || !is.numeric(outcome.mean) ||
         nrow(outcome.mean) != n || ncol(outcome.mean) != length(arms) ||
         !setequal(colnames(outcome.mean), as.character(arms)) || any(!is.finite(outcome.mean))))
        stop("outcome.mean must have finite predictions in named treatment columns")
    outcome.mean
}

# The training covariates are available when retcall = TRUE.
trained_on <- function(fit, newx, trt) {
    x <- fit$call$x
    if (is.null(x) || !identical(dim(x), dim(newx)) ||
        !identical(as.character(fit$trt.received), as.character(trt))) return(FALSE)
    if (is.data.frame(newx)) newx <- as.matrix(newx)
    isTRUE(all(x == newx))
}

policy_recommendations <- function(rule, newx, trt, arms) {
    if (inherits(rule, "subgroup_fitted")) {
        if (is.null(newx)) stop("Supply newx to evaluate a fitted rule on independent observations")
        if (!setequal(as.character(rule$trts), as.character(arms)))
            stop("Treatment levels differ between training and evaluation")
        if (trained_on(rule, newx, trt))
            warning("newx and trt match the training sample of a fitted rule. The estimate can be ",
                    "optimistic and its interval invalid. Use independent observations or ",
                    "crossfit.subgroup().", call. = FALSE)
        rule <- predict(rule, newx, type = "trt.group")
    } else if (inherits(rule, "subgroup_crossfit")) {
        if (!identical(as.character(rule$trt.received), as.character(trt)))
            stop("Use trt in the original order of the cross-fitted observations")
        rule <- rule$recommended.trts
    }
    if (!is.atomic(rule) || !is.null(dim(rule)) || !length(rule) %in% c(1L, length(trt)) ||
        anyNA(rule) || !all(rule %in% arms)) stop("Invalid treatment rule")
    rep_len(as.character(rule), length(trt))
}

# Within each recommendation group, the target mass determines the share
# of the mean. Only patients receiving the recommendation contribute residuals.
policy_scores <- function(y, trt, d, arms, w, q, u, balanced) {
    n <- length(y)
    agree <- trt == d
    if (!any(agree)) stop("No observations agree with the rule")
    m <- if (is.null(u)) numeric(n) else u[cbind(seq_len(n), match(d, colnames(u)))]
    r <- if (balanced) numeric(n) else agree * w / n
    diagnostics <- vector("list", length(arms))
    for (j in seq_along(arms)) {
        rec <- d == arms[j]
        keep <- rec & agree
        mass <- sum(q[rec])
        total <- sum(w[keep])
        if (balanced && mass > 0 && total <= 0)
            stop("No positive agreement weight for recommended treatment ", arms[j])
        eff <- if (total > 0) 1 / sum((w[keep] / total)^2) else 0
        if (balanced && mass > 0) r[keep] <- mass * (w[keep] / total)
        diagnostics[[j]] <- data.frame(treatment = arms[j], recommended = sum(rec),
                                       agreements = sum(keep), target.share = mass,
                                       weight.sum = total, effective.n = eff, stringsAsFactors = FALSE)
    }
    score <- if (balanced) n * (q * m + r * (y - m)) else m + agree * w * (y - m)
    list(score = score, prediction = m, r = r, diagnostics = do.call(rbind, diagnostics))
}
