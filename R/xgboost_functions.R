# Pointwise canonical loss at eta = offset + multiplier * score.
# The custom objective must supply both the weights and the chain rule.
boost_loss <- function(score, y, multiplier, w, offset, family, metric = FALSE) {
    eta <- offset + multiplier * score
    mu <- switch(family, gaussian = eta, binomial = stats::plogis(eta), poisson = exp(eta))
    if (any(!is.finite(mu))) stop("Non-finite fitted mean. Check offsets and boosting parameters.")
    if (metric) {
        loss <- switch(family,
                       gaussian = (eta - y)^2,
                       binomial = pmax(eta, 0) - y * eta + log1p(exp(-abs(eta))),
                       poisson = mu - y * eta)
        value <- weighted.mean(loss, w)
        if (family == "gaussian") value <- sqrt(value)
        return(list(metric = "benefit", value = value))
    }
    curvature <- switch(family, gaussian = 1, binomial = mu * (1 - mu), poisson = mu)
    list(grad = w * multiplier * (mu - y), hess = w * multiplier^2 * curvature)
}

# Do not retain the training DMatrix, fold responses or CV callbacks in
# the prediction function.
boost_predictor <- function(model) {
    force(model)
    function(x, type = "link") {
        drop(predict(model, newdata = x, outputmargin = TRUE))
    }
}

fit_sq_loss_xgboost <- function(x, y, trt, n.trts, wts, family, match.id, trt.multiplier,
                                params = list(max_depth = 3, eta = 0.05, nthread = 2,
                                              subsample = 0.623, colsample_bytree = 0.8),
                                nrounds = 500L, nfold = 5L, early_stopping_rounds = 50L,
                                offset = rep(0, length(y)), verbose = FALSE, folds = NULL, ...,
                                corrected.training = NULL, observed = y) {
    if (missing(early_stopping_rounds)) warning("'early_stopping_rounds' not set, defaulting to 50")
    if (missing(verbose) && !is.null(params$verbose)) verbose <- params$verbose
    params$verbose <- params$objective <- params$eval_metric <- NULL
    params$disable_default_eval_metric <- 1L
    if (is.null(params$base_score)) params$base_score <- 0
    if (is.null(params$nthread)) params$nthread <- 2L
    if (family == "poisson" && is.null(params$max_delta_step)) params$max_delta_step <- 0.7
    n <- nrow(x)
    if (is.null(folds)) {
        id <- cv_folds(n, match.id, nfold, minimum = 2L)
        folds <- split(seq_len(n), id)
    } else {
        rows <- unlist(folds, use.names = FALSE)
        if (!is.list(folds) || length(folds) < 2L || any(lengths(folds) == 0L) ||
            length(rows) != n || !setequal(rows, seq_len(n)))
            stop("folds must partition all observations")
        id <- rep(seq_along(folds), lengths(folds))[order(rows)]
        if (!is.null(match.id) && any(tapply(id, match.id, function(z) length(unique(z))) > 1L))
            stop("folds must keep each match.id intact")
    }
    # Refit the outcome model once per training set, before growing any trees.
    # Each vector is indexed by the original row number, including for shuffled folds.
    if (!is.null(corrected.training)) {
        responses <- lapply(seq_along(folds), function(j) {
            train <- which(id != j)
            if (length(unique(trt[train])) != n.trts) stop("A tuning fold is missing a treatment")
            r <- numeric(n)
            r[train] <- corrected.training(train)
            r
        })
    }
    # Public xgb.cv slices labels alongside features. Use exact row keys so that
    # outcomes, offsets and multipliers follow arbitrary fold order. Only our
    # callbacks consume labels. Disable automatic intercept fitting and metrics.
    if (n > 2^24) stop("Row indices exceed exact single-precision label range")
    data <- xgboost::xgb.DMatrix(x[, -1L, drop = FALSE], label = seq_len(n), weight = wts,
                                 nthread = params$nthread)
    calculate <- function(preds, dtrain, metric = FALSE) {
        i <- as.integer(xgboost::getinfo(dtrain, "label"))
        response <- if (metric) observed else y
        if (!metric && !is.null(corrected.training) && length(i) < n) {
            # The objective sees all rows except the omitted fold. Validation
            # metrics always use observed outcomes, including for two folds.
            omitted <- which(tabulate(id[i], length(folds)) == 0L)
            if (length(omitted) != 1L) stop("Expected exactly one omitted fold")
            response <- responses[[omitted]]
        }
        boost_loss(as.numeric(preds), response[i], trt.multiplier[i], wts[i], offset[i], family, metric)
    }
    evaluate <- function(preds, dtrain) calculate(preds, dtrain, TRUE)
    cv <- xgboost::xgb.cv(params = params, data = data, nrounds = nrounds,
                          nfold = length(folds), folds = folds, stratified = FALSE,
                          objective = calculate, custom_metric = evaluate, maximize = FALSE,
                          early_stopping_rounds = early_stopping_rounds, verbose = verbose, ...)
    rounds <- which.min(cv$evaluation_log[["test_benefit_mean"]])
    if (!length(rounds)) stop("No finite validation loss")
    model <- xgboost::xgb.train(params = params, data = data, nrounds = rounds,
                                objective = calculate, verbose = FALSE)
    list(predict = boost_predictor(model), model = model, coefficients = NULL, best.iter = rounds,
         evaluation.log = cv$evaluation_log, foldid = id)
}

fit_logistic_loss_xgboost <- fit_poisson_loss_xgboost <- fit_sq_loss_xgboost
