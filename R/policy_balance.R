# For each recommendation, the target includes patients who followed the
# rule. Give these patients a row in each group. Sampling weights keep the
# target fixed in both columns of cobalt's balance table.
policy_balance <- function(balance, newx, idx, trt, rules, arms, design) {
    if (identical(balance, FALSE)) return(NULL)
    if (is.null(newx)) stop("Supply newx for balance assessment")
    if (isTRUE(balance)) balance <- list()
    allowed <- c("stats", "thresholds", "binary", "continuous", "abs", "int", "poly")
    if (!is.list(balance) || (length(balance) &&
        (is.null(names(balance)) || anyDuplicated(names(balance)) ||
         !all(names(balance) %in% allowed))))
        stop("balance must be TRUE, FALSE or a named list of cobalt options: ",
             paste(allowed, collapse = ", "))
    if (!requireNamespace("cobalt", quietly = TRUE))
        stop("Install the suggested package 'cobalt' for balance assessment")
    x <- newx[idx, , drop = FALSE]
    received <- trt[idx]
    if (!is.data.frame(x)) x <- as.data.frame(as.matrix(x))
    arms <- as.character(arms)
    lapply(rules, function(d) {
        d <- d[idx]
        tables <- lapply(arms, function(a) {
            target <- which(d == a)
            agree <- target[received[target] == a]
            q <- design$target[target]
            w <- design$weights[agree]
            # cobalt computes a weighted standard deviation in each group.
            if (sum(q > 0) < 2L || sum(w > 0) < 2L) return(NULL)
            # Group 0 is the target, group 1 is the agreement sample.
            # Scale each set of weights to mean one within its group.
            n <- length(target)
            k <- length(agree)
            args <- list(x = x[c(target, agree), , drop = FALSE],
                         treat = rep(0:1, c(n, k)),
                         weights = c(rep(1, n), k * (w / sum(w))),
                         s.weights = c(n * (q / sum(q)), rep(1, k)),
                         method = "weighting", un = TRUE, quick = FALSE,
                         s.d.denom = "control", continuous = "std", binary = "raw")
            if (length(balance)) args[names(balance)] <- balance
            do.call(cobalt::bal.tab, args)
        })
        stats::setNames(tables, arms)
    })
}
