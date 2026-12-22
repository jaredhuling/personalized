# Limit controls to model parameters. Training rows, families and prediction
# scales are determined by the nuisance specification within each fold.
nuisance_controls <- function(learner, args) {
    defaults <- switch(learner,
        gam = list(k = 5L, select = TRUE),
        xgboost = list(nrounds = 100L, max_depth = 3L, eta = 0.05, nthread = 1L,
                       min_child_weight = 1, subsample = 1, colsample_bytree = 1,
                       lambda = 1, alpha = 0))
    extra <- if (learner == "gam") "linear" else c("nfolds", "foldid")
    allowed <- c(names(defaults), extra)
    if (!is.list(args) || (length(args) && (is.null(names(args)) ||
        anyDuplicated(names(args)) || !all(names(args) %in% allowed))))
        stop("Supply distinct named learner.args for ", learner, " from ",
             paste(allowed, collapse = ", "))
    for (key in names(args)) {
        v <- args[[key]]
        valid <- if (key == "select") {
            is.logical(v) && length(v) == 1L && !is.na(v)
        } else if (key == "linear") {
            is.null(dim(v)) && length(v) > 0L && !anyNA(v) && !anyDuplicated(v) &&
                ((is.character(v) && all(nzchar(v))) ||
                 (is.numeric(v) && all(is.finite(v) & v > 0 & v == floor(v))))
        } else if (key == "foldid") {
            is.atomic(v) && is.null(dim(v)) && !anyNA(v) && length(unique(v)) >= 2L
        } else if (key == "nrounds") {
            is.numeric(v) && length(v) > 0L && is.null(dim(v)) && !anyDuplicated(v) &&
                all(is.finite(v) & v >= 1 & v <= .Machine$integer.max & v == floor(v))
        } else {
            is.numeric(v) && length(v) == 1L && is.null(dim(v)) && is.finite(v) &&
                if (key %in% c("k", "max_depth", "nfolds", "nthread")) {
                    min.value <- switch(key, k = 3L, nfolds = 2L, 1L)
                    v == floor(v) && v >= min.value && v <= .Machine$integer.max
                } else if (key %in% c("eta", "subsample", "colsample_bytree")) {
                    v > 0 && v <= 1
                } else v >= 0
        }
        if (!valid) stop("Invalid ", learner, " control '", key, "'")
        defaults[[key]] <- v
    }
    if (learner == "xgboost" && any(extra %in% names(args))) {
        if (length(defaults$nrounds) == 1L)
            stop("Supply multiple nrounds to tune XGBoost with nfolds or foldid")
        if (all(extra %in% names(args))) stop("Supply only one of nfolds and foldid")
    }
    defaults
}

# Use internal names both for formula construction and for tree features.
nuisance_features <- function(x) {
    z <- as.matrix(x)
    colnames(z) <- paste0("z", seq_len(ncol(z)))
    z
}

fit_nuisance_models <- function(spec, family, x, group, y, id, arms) {
    args <- spec$args
    if (is.character(args$linear)) {
        if (anyDuplicated(colnames(x))) stop("Use unique predictor names for linear terms")
        args$linear <- match(args$linear, colnames(x))
    }
    if (anyNA(args$linear) || any(args$linear > ncol(x)))
        stop("Unknown predictor in learner.args$linear")
    z <- nuisance_features(x)
    prop <- spec$role == "propensity"
    labels <- if (prop) "propensity" else as.character(arms)
    tune <- length(args$nrounds) > 1L
    if (tune) {
        if (is.null(args$foldid)) {
            k <- if (is.null(args$nfolds)) min(5L, nrow(z)) else args$nfolds
            folds <- cv_folds(nrow(z), id, k, minimum = 2L)
        } else folds <- nuisance_partition(args$foldid, nrow(z), id, 2L, "XGBoost foldid")
        args$foldid <- args$nfolds <- NULL
    }
    models <- tuning <- vector("list", length(labels))
    for (j in seq_along(labels)) {
        keep <- if (prop) seq_len(nrow(z)) else which(group == j)
        if (prop) {
            response <- group - 1L
        } else {
            response <- as.numeric(y[keep])
            # No finite constant logit or log mean exists at a boundary.
            boundary <- (family == "binomial" && all(response == response[1L])) ||
                        (family == "poisson" && all(response == 0))
            if (boundary && spec$scale == "link")
                stop("No finite link prediction for a treatment in the training sample. ",
                     "Use response-scale means or a different outcome model.")
            if (all(response == response[1L])) {
                models[[j]] <- response[1L]
                next
            }
        }
        features <- if (prop) z else z[keep, , drop = FALSE]
        if (spec$learner == "gam") {
            models[[j]] <- nuisance_gam(features, response, family, args)
        } else {
            params <- args
            if (tune) {
                cv <- tune_nuisance_boost(features, response, family, args, folds[keep])
                tuning[[j]] <- data.frame(model = labels[j], cv, stringsAsFactors = FALSE)
                params$nrounds <- cv$nrounds[cv$selected]
            }
            models[[j]] <- nuisance_boost(features, response, family, params)
        }
    }
    result <- structure(list(learner = spec$learner, fits = models), class = "nuisance_models")
    if (tune) result$tuning <- do.call(rbind, tuning)
    result
}

nuisance_gam <- function(x, y, family, args) {
    distinct <- vapply(seq_len(ncol(x)), function(j) length(unique(x[, j])), integer(1))
    smooth <- distinct >= args$k
    smooth[args$linear] <- FALSE
    terms <- colnames(x)
    terms[smooth] <- sprintf("s(%s, bs = 'cr', k = %d)", terms[smooth], args$k)
    terms <- terms[distinct > 1L]
    rhs <- if (length(terms)) paste(terms, collapse = " + ") else "1"
    k <- if (family == "multinomial") max(y) else 1L
    size <- 1L + length(terms) + sum(smooth) * (args$k - 2L)
    if (k * size >= nrow(x))
        stop("Too few training observations for this additive model. Reduce k or the number of predictors.")
    form <- stats::as.formula(paste("y ~", rhs), env = asNamespace("mgcv"))
    if (k > 1L) {
        extra <- stats::as.formula(paste("~", rhs), env = asNamespace("mgcv"))
        form <- c(list(form), rep(list(extra), k - 1L))
        family <- mgcv::multinom(K = k)
    }
    mgcv::gam(form, data = data.frame(y = y, x), family = family, method = "REML",
              select = args$select)
}

nuisance_boost <- function(x, y, family, args) {
    rounds <- args$nrounds
    args$nrounds <- NULL
    args$objective <- switch(family, gaussian = "reg:squarederror", binomial = "binary:logistic",
                             poisson = "count:poisson", multinomial = "multi:softprob")
    if (family == "multinomial") args$num_class <- max(y) + 1L
    train <- xgboost::xgb.DMatrix(x, label = y, nthread = args$nthread)
    xgboost::xgb.train(params = args, data = train, nrounds = rounds, verbose = 0)
}

# Each training fold supplies a single path. Pool the validation losses
# over observations so that unequal fold sizes retain their sample shares.
tune_nuisance_boost <- function(x, y, family, args, folds) {
    if (length(unique(folds)) < 2L) stop("XGBoost tuning requires at least two folds per model")
    grid <- sort(as.integer(args$nrounds))
    args$nrounds <- max(grid)
    total <- numeric(length(grid))
    for (i in unique(folds)) {
        test <- folds == i
        train <- y[!test]
        if ((family %in% c("binomial", "multinomial") && !all(unique(y) %in% train)) ||
            (family == "poisson" && all(train == 0)))
            stop("An XGBoost tuning sample lacks an outcome class or positive count. ",
                 "Change the tuning folds or specify a single nrounds.")
        model <- nuisance_boost(x[!test, , drop = FALSE], train, family, args)
        newx <- x[test, , drop = FALSE]
        observed <- y[test]
        for (j in seq_along(grid)) {
            eta <- predict(model, newdata = newx, outputmargin = TRUE,
                           iterationrange = c(1L, grid[j]))
            loss <- if (family == "gaussian") {
                (observed - eta)^2
            } else if (family == "multinomial") {
                rows <- seq_along(observed)
                top <- eta[cbind(rows, max.col(eta, ties.method = "first"))]
                log(rowSums(exp(eta - top))) + (top - eta[cbind(rows, observed + 1L)])
            } else canonical_loss(eta, observed, family)
            total[j] <- total[j] + sum(loss)
        }
    }
    if (any(!is.finite(total))) stop("Non-finite XGBoost validation loss")
    data.frame(nrounds = grid, loss = total / nrow(x), selected = seq_along(grid) == which.min(total))
}

predict_nuisance_models <- function(model, x, arms, prop, scale) {
    z <- nuisance_features(x)
    gam <- model$learner == "gam"
    if (gam) z <- as.data.frame(z)
    link <- !prop && scale == "link"
    one <- function(fit) {
        if (is.numeric(fit)) return(rep(fit, nrow(x)))
        if (gam) return(predict(fit, newdata = z, type = if (link) "link" else "response"))
        predict(fit, newdata = z, outputmargin = link)
    }
    if (prop) {
        p <- one(model$fits[[1L]])
        if (length(arms) == 2L) return(as.numeric(p))
        colnames(p) <- arms
        # Softmax predictions are returned in single precision by XGBoost.
        return(p / rowSums(p))
    }
    u <- do.call(cbind, lapply(model$fits, one))
    colnames(u) <- arms
    u
}
