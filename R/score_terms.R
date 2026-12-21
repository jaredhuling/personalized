# Restrict score terms to predictors and transformations for which the
# parameters estimated in the training sample are retained by model.frame.
check_score_term <- function(expr, vars) {
    if (is.name(expr) && as.character(expr) %in% c(vars, ".")) return()
    if (is.numeric(expr) || is.logical(expr)) return()
    if (is.call(expr)) {
        fun <- paste(deparse(expr[[1L]]), collapse = "")
        if (fun %in% c("splines::ns", "splines::bs", "poly", "stats::poly")) {
            if (length(expr) >= 2L && is.name(expr[[2L]]) &&
                as.character(expr[[2L]]) %in% vars &&
                all(vapply(as.list(expr)[-(1:2)], function(a) is.numeric(a) || is.logical(a),
                           logical(1)))) return()
        } else if (fun %in% c("+", "-", "*", "/", ":", "^", "(", "I", "log", "sqrt", "abs")) {
            for (arg in as.list(expr)[-1L]) {
                if (is.call(arg) && fun %in% c("I", "log", "sqrt", "abs") &&
                    any(all.names(arg) %in% c("ns", "bs", "poly")))
                    stop("Use spline and polynomial terms directly in score.formula")
                check_score_term(arg, vars)
            }
            return()
        }
    }
    stop("Unsupported score.formula term. Use columns of x, interactions, powers, poly() or splines::ns()")
}

score_matrix <- function(x, terms, vars) {
    colnames(x) <- vars
    frame <- stats::model.frame(terms, data = as.data.frame(x), na.action = stats::na.fail)
    terms <- attr(frame, "terms")
    z <- stats::model.matrix(terms, frame)
    index <- attr(z, "assign")
    z <- z[, index != 0L, drop = FALSE]
    if (!ncol(z) || nrow(z) != nrow(x) || any(!is.finite(z)))
        stop("score.formula must yield finite predictors for each observation")
    list(x = z, terms = terms, vars = vars, groups = attr(terms, "term.labels")[index[index != 0L]])
}

score_design <- function(x, formula, group) {
    vars <- colnames(x)
    if (is.null(vars)) vars <- paste0("V", seq_len(ncol(x)))
    if (!is.null(formula)) {
        if (!inherits(formula, "formula") || length(formula) != 2L)
            stop("Supply a one-sided score.formula")
        if (anyNA(vars) || any(!nzchar(vars)) || anyDuplicated(vars))
            stop("score.formula requires distinct predictor names")
        if (!is.null(group)) stop("score.formula defines the groups. Omit group.")
        check_score_term(formula[[2L]], vars)
        environment(formula) <- asNamespace("stats")
        return(score_matrix(x, formula, vars))
    }
    if (!is.null(group)) {
        if (!(is.numeric(group) || is.character(group) || is.factor(group)) ||
            !is.null(dim(group)) || length(group) != ncol(x) || anyNA(group) ||
            any(!nzchar(as.character(group))))
            stop("Supply one group label per column of x")
        group <- as.character(group)
    }
    list(x = x, vars = vars, groups = group)
}

score_predictor <- function(predict, terms, vars) {
    force(predict)
    force(terms)
    force(vars)
    function(x, type = "link") predict(score_matrix(as.matrix(x), terms, vars)$x, type)
}
