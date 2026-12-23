#' Validation of subgroup identification models
#'
#' @description Estimates subgroup treatment effects by repeated sample
#' splitting or bootstrap bias correction.
#'
#' @param model A model fitted by \code{\link{fit.subgroup}} with \code{retcall = TRUE}.
#' @param method With \code{"training_test_replication"}, we fit the model on
#' each training sample and estimate subgroup effects on the corresponding
#' test sample. With \code{"boot_bias_correction"}, we estimate and subtract
#' the optimism in the original estimates using the bootstrap (Harrell et al., 1996).
#' @param B Number of replications, an integer of at least two.
#' @param train.fraction Proportion of observations or matched sets assigned to the training
#' sample in each split. Applies only to \code{"training_test_replication"}.
#' @param benefit.score.quantiles Probabilities strictly between 0 and 1.
#' We use the corresponding quantiles of the training sample benefit scores
#' as additional cutoffs. For example, \code{0.5} gives the training sample median.
#' @param parallel If \code{TRUE}, replications run in parallel when a
#' \code{foreach} backend is registered. This option also sets
#' \code{parallel = FALSE} in the model fitting call to avoid nested parallelism.
#' @section Worked example:
#' Repeated sample splitting and bootstrap bias correction.
#' \code{vignette("treatment_rule_evaluation", package = "personalized")}.
#' @seealso \code{\link{fit.subgroup}}, \code{\link{plot.subgroup_validated}}
#' and \code{\link{print.subgroup_validated}}.
#' @references Chen, S., Tian, L., Cai, T. and Yu, M. (2017), A general statistical framework for subgroup identification
#' and comparative treatment scoring. Biometrics. \doi{10.1111/biom.12676}.
#'
#' Harrell, F. E., Lee, K. L., and Mark, D. B. (1996). Tutorial in biostatistics multivariable prognostic models: issues in developing models,
#' evaluating assumptions and adequacy, and measuring and reducing errors. Statistics in medicine, 15, 361-387.
#' \doi{10.1002/(SICI)1097-0258(19960229)15:4<361::AID-SIM168>3.0.CO;2-4}
#' @details We estimate weighted means within combinations of treatment
#' received and treatment recommended. For each recommendation we compare
#' patients who received that treatment with patients who received any
#' other treatment. The overall contrast compares all patients who received
#' the recommended treatment with all patients who received another treatment.
#' See \code{\link{subgroup.effects}} for the definitions and
#' \code{\link{policy.value}} for evaluation of a fixed treatment rule.
#'
#' We estimate cutoffs in each training sample. For balancing weights,
#' \code{fit.subgroup()} requires a weight function for validation. We
#' compute the weights separately in each training and test sample. For
#' bootstrap bias correction we recompute the weights in each bootstrap
#' sample and retain the original weights for the original sample. When
#' weights depend on sample characteristics, e.g., stratum frequencies,
#' compute those quantities within the function.
#'
#' A bootstrap sample can include several copies of a patient. We assign
#' all copies to the same fold when selecting tuning parameters. Otherwise,
#' the validation error is computed in part on patients used for fitting,
#' which favors complex models and overstates the optimism. Functions that
#' accept \code{match.id} receive an identifier for the copies of each patient.
#' Some optimism can remain after the correction. In simulations with 300
#' patients and 50 covariates, repeated sample splitting had less bias.
#'
#' For propensity score weighting we retain the original design weights
#' for observations in the evaluation sample. Both weight functions and
#' propensity score models must exclude outcomes. The standard deviations
#' describe variation across replications. They do not quantify sampling
#' uncertainty in the value of the estimated treatment rule. Empty cells
#' yield missing estimates.
#' @return An object of class \code{"subgroup_validated"}
#' \item{avg.results}{Averages of the subgroup estimates across replications
#' using the cutoff specified in \code{fit.subgroup()}.}
#' \item{se.results}{Between-replication standard deviations for \code{avg.results}.}
#' \item{boot.results}{Results for each replication, including coefficient
#' estimates when available.}
#' \item{avg.quantile.results}{Averages of the subgroup estimates for each
#' quantile specified in \code{benefit.score.quantiles}.}
#' \item{se.quantile.results}{Between-replication standard deviations for
#' \code{avg.quantile.results}.}
#' \item{boot.results.quantiles}{Results for each replication and quantile.}
#' \item{valid.replicates}{Number of finite estimates of each subgroup effect
#' at the cutoff specified in \code{fit.subgroup()}.}
#' \item{target, weight.type}{Target population and source of the weights.}
#' \item{tau}{Time horizon for restricted mean survival, when applicable.}
#' \item{family}{Outcome family.}
#' \item{loss}{Loss used to fit the benefit score.}
#' \item{method}{Method used for subgroup identification.}
#' \item{n.trts}{Number of treatment levels.}
#' \item{trts}{Treatment levels.}
#' \item{comparison.trts}{Treatment levels other than the reference.}
#' \item{reference.trt}{Reference treatment.}
#' \item{larger.outcome.better}{Whether larger outcomes are preferable.}
#' \item{cutpoint}{Benefit score cutoff value used for determining subgroups}
#' \item{val.method}{Method used for validation}
#' \item{iterations}{Number of replications used in the validation process}
#' \item{nobs}{Number of observations in \code{x} provided to \code{\link[personalized]{fit.subgroup}}}
#' \item{nvars}{Number of variables in \code{x} provided to \code{\link[personalized]{fit.subgroup}}}
#' @references Huling, J.D. and Yu, M. (2021), Subgroup Identification Using the personalized Package.
#' Journal of Statistical Software 98(5), 1-60. \doi{10.18637/jss.v098.i05}.
#' @importFrom stats predict sd
#' @import foreach
#' @examples
#' library(personalized)
#'
#' set.seed(123)
#' n.obs  <- 500
#' n.vars <- 20
#' x <- matrix(rnorm(n.obs * n.vars, sd = 3), n.obs, n.vars)
#'
#'
#' # simulate non-randomized treatment
#' xbetat   <- 0.5 + 0.5 * x[,11] - 0.5 * x[,13]
#' trt.prob <- exp(xbetat) / (1 + exp(xbetat))
#' trt01    <- rbinom(n.obs, 1, prob = trt.prob)
#'
#' trt      <- 2 * trt01 - 1
#'
#' # simulate response
#' delta <- 2 * (0.5 + x[,2] - x[,3] - x[,11] + x[,1] * x[,12])
#' xbeta <- x[,1] + x[,11] - 2 * x[,12]^2 + x[,13]
#' xbeta <- xbeta + delta * trt
#'
#' # continuous outcomes
#' y <- drop(xbeta) + rnorm(n.obs, sd = 2)
#'
#' # create function for fitting propensity score model
#' prop.func <- function(x, trt)
#' {
#'     # fit propensity score model
#'     propens.model <- cv.glmnet(y = trt,
#'                                x = x, family = "binomial")
#'     pi.x <- predict(propens.model, s = "lambda.min",
#'                     newx = x, type = "response")[,1]
#'     pi.x
#' }
#'
#' subgrp.model <- fit.subgroup(x = x, y = y,
#'                              trt = trt01,
#'                              propensity.func = prop.func,
#'                              loss   = "sq_loss_lasso",
#'                              nfolds = 3)
#'
#'
#' x.test <- matrix(rnorm(10 * n.obs * n.vars, sd = 3), 10 * n.obs, n.vars)
#'
#'
#' # simulate non-randomized treatment
#' xbetat.test   <- 0.5 + 0.5 * x.test[,11] - 0.5 * x.test[,13]
#' trt.prob.test <- exp(xbetat.test) / (1 + exp(xbetat.test))
#' trt01.test    <- rbinom(10 * n.obs, 1, prob = trt.prob.test)
#'
#' trt.test      <- 2 * trt01.test - 1
#'
#' # simulate response
#' delta.test <- 2 * (0.5 + x.test[,2] - x.test[,3] - x.test[,11] + x.test[,1] * x.test[,12])
#' xbeta.test <- x.test[,1] + x.test[,11] - 2 * x.test[,12]^2 + x.test[,13]
#' xbeta.test <- xbeta.test + delta.test * trt.test
#'
#' y.test <- drop(xbeta.test) + rnorm(10 * n.obs, sd = 2)
#'
#' valmod <- validate.subgroup(subgrp.model, B = 2,
#'                             method = "training_test_replication",
#'                             train.fraction = 0.75)
#' valmod
#'
#' print(valmod, which.quant = c(4, 5))
#'
#' @export
validate.subgroup <- function(model,
                              B              = 50L,
                              method         = c("training_test_replication",
                                                 "boot_bias_correction"),
                              train.fraction = 0.75,
                              benefit.score.quantiles = c(0.1666667, 0.3333333, 0.5000000, 0.6666667, 0.8333333),
                              parallel       = FALSE) {
    method <- match.arg(method)
    if (!inherits(model, "subgroup_fitted") || is.null(model$call))
        stop("Supply a fit.subgroup() model fitted with retcall = TRUE")
    check_refit_weights(model)
    if (length(B) != 1L || !is.finite(B) || B < 2 || B != as.integer(B))
        stop("B must be an integer of at least two")
    if (!is.finite(train.fraction) || train.fraction <= 0 || train.fraction >= 1)
        stop("train.fraction must be between 0 and 1")
    if (!length(benefit.score.quantiles)) benefit.score.quantiles <- (1:5) / 6
    q <- benefit.score.quantiles
    if (!is.numeric(q) || any(!is.finite(q) | q <= 0 | q >= 1))
        stop("All quantiles must be strictly between 0 and 1")
    if (is.null(model$weights)) stop("Please refit with the current version of personalized")
    x <- model$call$x
    n.obs <- nrow(x)
    bootstrap <- method == "boot_bias_correction"
    if (bootstrap && n.obs < ncol(x)) warning("Prefer train/test validation in high dimensions")
    if (parallel && !is.null(model$call$parallel)) model$call$parallel <- FALSE
    tau <- attr(model$subgroup.trt.effects, "tau")
    original <- if (bootstrap) validation_effects(model, model$benefit.scores, model$y,
                                                 model$trt.received, model$weights, q, tau)
    run <- function(i) validation_replicate(model, train.fraction, q, tau, bootstrap, original)
    i <- NULL
    if (parallel && foreach::getDoParRegistered()) {
        results <- foreach(i = seq_len(B)) %dopar% run(i)
    } else results <- lapply(seq_len(B), run)

    benefit.score.quantiles <- q
    n.quantiles <- length(q)
    cn <- validation_coefs(model)
    coefmat <- matrix(NA_real_, length(cn), B, dimnames = list(names(cn), paste0("B", seq_len(B))))
    for (b in seq_len(B)) {
        cb <- results[[b]]$coef
        if (length(cb) == length(cn)) coefmat[, b] <- cb
    }
    template <- model$subgroup.trt.effects$avg.outcomes
    collect <- function(j) {
        z <- lapply(results, function(r) r$effects[[j]])
        cells <- function(i) {
            arr <- array(unlist(lapply(z, "[[", i), use.names = FALSE),
                         c(dim(template), B), dimnames = c(dimnames(template), list(NULL)))
            aperm(arr, c(3L, 1L, 2L))
        }
        list(do.call(rbind, lapply(z, "[[", 1L)), cells(2L), cells(3L),
             coefmat, vapply(z, "[[", numeric(1L), 4L))
    }
    boot.list <- collect(1L)
    boot.list.quantiles <- lapply(1L + seq_len(n.quantiles), collect)

    summary.stats    <- list(colMeans(boot.list[[1]], na.rm = TRUE),
                             apply(boot.list[[2]], c(2, 3), function(x) mean(x, na.rm = TRUE)),
                             apply(boot.list[[3]], c(2, 3), function(x) mean(x, na.rm = TRUE)),
                             mean(boot.list[[5]], na.rm = TRUE))

    summary.stats.se <- list(apply(boot.list[[1]], 2, function(x) sd(x, na.rm = TRUE)),
                             apply(boot.list[[2]], c(2, 3), function(x) sd(x, na.rm = TRUE)),
                             apply(boot.list[[3]], c(2, 3), function(x) sd(x, na.rm = TRUE)),
                             sd(boot.list[[5]], na.rm = TRUE))

    names(summary.stats) <- names(model$subgroup.trt.effects)
    names(boot.list) <- 1:length(names(boot.list))
    names(boot.list)[c(1:3, 5)] <- names(summary.stats)
    names(boot.list)[4] <- "coefficients"

    colnames(boot.list[[1]]) <- names(model$subgroup.trt.effects$subgroup.effects)

    summary.stats.quantile <- summary.stats.quantile.se <- vector(mode = "list", length = n.quantiles)
    for (q in 1:n.quantiles)
    {
        summary.stats.quantile[[q]]    <- list(colMeans(boot.list.quantiles[[q]][[1]], na.rm = TRUE),
                                               apply(boot.list.quantiles[[q]][[2]], c(2, 3), function(x) mean(x, na.rm = TRUE)),
                                               apply(boot.list.quantiles[[q]][[3]], c(2, 3), function(x) mean(x, na.rm = TRUE)),
                                               mean(boot.list.quantiles[[q]][[5]], na.rm = TRUE))

        summary.stats.quantile.se[[q]] <- list(apply(boot.list.quantiles[[q]][[1]], 2, function(x) sd(x, na.rm = TRUE)),
                                               apply(boot.list.quantiles[[q]][[2]], c(2, 3), function(x) sd(x, na.rm = TRUE)),
                                               apply(boot.list.quantiles[[q]][[3]], c(2, 3), function(x) sd(x, na.rm = TRUE)),
                                               sd(boot.list.quantiles[[q]][[5]], na.rm = TRUE))

        names(summary.stats.quantile[[q]]) <- names(model$subgroup.trt.effects)

        names(summary.stats.quantile[[q]]$subgroup.effects) <- names(model$subgroup.trt.effects$subgroup.effects)
        dimnames(summary.stats.quantile[[q]]$sample.sizes)  <- dimnames(model$subgroup.trt.effects$sample.sizes)

        names(summary.stats.quantile.se[[q]][[1]])          <- names(model$subgroup.trt.effects$subgroup.effects)
        dimnames(summary.stats.quantile.se[[q]][[3]])       <- dimnames(model$subgroup.trt.effects$sample.sizes)

        names(summary.stats.quantile.se[[q]]) <- paste("SE", names(summary.stats), sep = ".")

        names(boot.list.quantiles[[q]]) <- 1:length(names(boot.list))
        names(boot.list.quantiles[[q]])[c(1:3, 5)] <- names(summary.stats)
        names(boot.list.quantiles[[q]])[4] <- "coefficients"

        colnames(boot.list.quantiles[[q]][[1]]) <- names(model$subgroup.trt.effects$subgroup.effects)
    }

    names(summary.stats.quantile) <- names(summary.stats.quantile.se) <-
        names(boot.list.quantiles) <- paste0("Quant_", round(100 * benefit.score.quantiles))


    names(summary.stats$subgroup.effects) <- names(model$subgroup.trt.effects$subgroup.effects)
    dimnames(summary.stats$sample.sizes)  <- dimnames(model$subgroup.trt.effects$sample.sizes)

    names(summary.stats.se[[1]])          <- names(model$subgroup.trt.effects$subgroup.effects)
    dimnames(summary.stats.se[[3]])       <- dimnames(model$subgroup.trt.effects$sample.sizes)

    names(summary.stats.se) <- paste("SE", names(summary.stats), sep = ".")

    names(summary.stats.quantile) <- names(summary.stats.quantile.se) <- paste0("Quantile_", round(100 * benefit.score.quantiles))

    ret <- list(avg.results  = summary.stats,    # means
                se.results   = summary.stats.se, # std errors
                boot.results = boot.list,        # this is a list of results for each iter
                avg.quantile.results = summary.stats.quantile,
                se.quantile.results  = summary.stats.quantile.se,
                boot.results.quantiles = boot.list.quantiles,
                target = model$target, weight.type = model$weight.type, tau = tau,
                valid.replicates = colSums(is.finite(boot.list[[1]])),
                family       = model$family,     # model family
                loss         = model$loss,       # model loss
                method       = model$method,     # subgroup method (weighting vs a-learning)
                n.trts       = model$n.trts,
                comparison.trts       = model$comparison.trts,
                reference.trt         = model$reference.trt,
                trts                  = model$trts,
                larger.outcome.better = model$larger.outcome.better,
                cutpoint              = model$cutpoint,
                val.method   = method,
                iterations   = B,
                nobs         = n.obs,
                nvars        = NCOL(x))
    class(ret) <- "subgroup_validated"
    ret
}

validation_coefs <- function(model) {
    cf <- model$coefficients
    as_vector <- function(m) stats::setNames(as.numeric(m), if (is.null(dim(m))) names(m) else rownames(m))
    if (is.list(cf)) return(unlist(lapply(cf, as_vector)))
    as_vector(cf)
}

validation_effects <- function(fit, scores, y, trt, weights, q, tau) {
    if (!identical(treatment_levels(trt), fit$trts))
        stop("A validation split lacks a treatment arm. Increase the size of the smaller split.")
    thresholds <- c(fit$threshold, quantile(fit$benefit.scores, probs = q, names = FALSE))
    lapply(thresholds, function(cut) {
        subgroup.effects(scores, y, trt, cutpoint = cut, larger.outcome.better = fit$larger.outcome.better,
                         reference.trt = fit$reference.trt, weights = weights, tau = tau)
    })
}

# Balancing weights are joint functions of the current sample. A vector
# computed before the split cannot reconstruct the design for either subset.
check_refit_weights <- function(model) {
    if (!is.null(model$call$weights) && !is.function(model$call$weights))
        stop("Refitting requires a balancing weight function. Fit with weights = function(x, trt) ...")
}

refit_subgroup <- function(model, idx, keep.nuisance = FALSE) {
    args <- model$call
    if (!is.null(args$match.id)) {
        args$match.id <- droplevels(args$match.id[idx])
    } else if (anyDuplicated(idx) && is.null(args[["foldid"]]) && is.null(args[["folds"]])) {
        # Copies of a patient in a bootstrap sample must share a tuning fold.
        # Prespecified folds already have this property.
        args$match.id <- factor(idx)
    }
    args$x <- args$x[idx, , drop = FALSE]
    args$trt <- model$trt.received[idx]
    if (!identical(treatment_levels(args$trt), model$trts)) stop("A resample lacks a treatment arm")
    args$y <- model$y[idx]
    args$retcall <- FALSE
    args$keep.nuisance <- keep.nuisance
    if (!is.null(args$target.weights)) args$target.weights <- args$target.weights[idx]
    args$augment.func <- subset_nuisance(args$augment.func, idx)
    args$propensity.func <- subset_nuisance(args$propensity.func, idx)
    if (!is.null(args$foldid)) args$foldid <- as.integer(factor(args$foldid[idx]))
    if (!is.null(args$folds)) {
        id <- integer(model$nobs)
        for (j in seq_along(args$folds)) id[args$folds[[j]]] <- j
        args$folds <- split(seq_along(idx), id[idx])
    }
    do.call(fit.subgroup, args)
}

validation_replicate <- function(model, fraction, q, tau, bootstrap, original) {
    args <- model$call
    x <- args$x
    n <- nrow(x)
    units <- if (is.null(args$match.id)) as.list(seq_len(n)) else
        split(seq_len(n), args$match.id, drop = TRUE)
    size <- if (bootstrap) length(units) else floor(length(units) * fraction)
    if (!size) stop("Empty training sample")
    sample <- units[sample.int(length(units), size, replace = bootstrap)]
    idx <- unlist(sample, use.names = FALSE)
    fit <- refit_subgroup(model, idx)
    test <- if (bootstrap) seq_len(n) else setdiff(seq_len(n), idx)
    scores <- fit$predict(x[test, , drop = FALSE])
    test.weights <- model$weights[test]
    if (!bootstrap && !is.null(args$weights)) {
        a <- model$trt.received[test]
        if (!identical(treatment_levels(a), model$trts))
            stop("A validation split lacks a treatment arm. Increase the size of the smaller split.")
        test.id <- if (!is.null(args$match.id)) droplevels(args$match.id[test])
        test.weights <- training_balance(x[test, , drop = FALSE], a, args$weights,
                                         args$target.weights[test], test.id)$weights
    }
    effects <- validation_effects(fit, scores, model$y[test], model$trt.received[test],
                                  test.weights, q, tau)
    if (bootstrap) {
        apparent <- validation_effects(fit, fit$benefit.scores, fit$y, fit$trt.received,
                                       fit$weights, q, tau)
        correct <- function(base, train, test) Map(function(a, b, c) a - (b - c), base, train, test)
        effects <- Map(correct, original, apparent, effects)
    }
    list(effects = effects, coef = validation_coefs(fit))
}
