#' Covariate balance and weight variability by treatment
#'
#' @description Compares covariate balance before and after weighting and
#' displays the effective sample size and concentration of the weights.
#' @param x A result from \code{\link{covariate.balance}}, a fitted
#' \code{\link{fit.subgroup}} model with \code{retcall = TRUE}, or a named
#' list of such objects. A list can represent different weighting procedures,
#' values of a tuning parameter or groups defined by recommended treatment.
#' @param type Quantity to display. See Details.
#' @param comparison Compare each treatment with the target population
#' (\code{"target"}) or each pair of treatments (\code{"pairwise"}).
#' Effective sample sizes, maximum weights and the comparison of balance
#' with effective sample size are defined by treatment.
#' @param reference Optional nonnegative location of a vertical reference line
#' on the horizontal axis, in the units of the displayed statistic.
#' @param top For covariates, terms and constraints, number of rows to retain, in
#' decreasing order of the largest difference after weighting across panels.
#' The default displays all rows.
#' @param connect With \code{type = "tradeoff"}, join points for each
#' treatment in list order. Use for an ordered sequence of tuning parameters
#' evaluated on the same sample with the same target and covariates.
#' @details
#' \describe{
#' \item{\code{"covariates"}}{Absolute standardized differences in means.
#' For a fitted model the default uses the original covariates.}
#' \item{\code{"constraints"}}{Absolute standardized differences and the
#' bounds specified for stable or entropy balancing. By default all
#' requested comparisons appear. Specify \code{comparison} to restrict the
#' display to target or pairwise differences. Requires full-sample results
#' with stored bounds.}
#' \item{\code{"terms"}}{Largest absolute standardized difference over
#' linear combinations of columns in each term. A fitted model supplies
#' its score terms. For other comparisons use \code{formula}, \code{group}
#' or \code{score = TRUE} in \code{\link{covariate.balance}}.}
#' \item{\code{"energy"}, \code{"kernel"}}{Energy distance or squared
#' maximum mean discrepancy for a Gaussian kernel. Supply a fitted model
#' or request these statistics in \code{\link{covariate.balance}}.
#' The distance calculations require quadratic storage.}
#' \item{\code{"ess"}}{Number of patients and effective sample size
#' \eqn{(\sum_i w_i)^2 / \sum_i w_i^2} within each treatment.}
#' \item{\code{"max.weight"}}{Largest share of the total weight in each
#' treatment, expressed as a percentage. Before weighting this is
#' \eqn{100/n_a} for a treatment received by \eqn{n_a} patients.}
#' \item{\code{"tradeoff"}}{Effective sample size against the largest
#' absolute standardized difference from the target among nonconstant
#' columns after weighting. Each point represents one treatment in one
#' analysis. The comparison uses column differences even for a grouped
#' basis. The plot does not use outcomes to select a weighting procedure.}
#' }
#' Both stages use the same target distribution. A bound on differences
#' from the target generally allows twice that difference between treatments.
#' A bound for individual columns need not hold for their linear combinations.
#' Undefined comparisons have no point. A list element with zero target
#' mass (\code{NULL}) is omitted with a warning.
#' @return A \code{ggplot} object. The data used in the plot are in
#' its \code{data} component.
#' @seealso \code{\link{covariate.balance}}, \code{\link{create.balancing.function}},
#' \code{\link{check.overlap}}
#' @examples
#' x <- cbind(age = c(30, 40, 50, 40, 50, 60), z = c(0, 0, 1, 0, 1, 1))
#' a <- rep(0:1, each = 3)
#' d <- covariate.balance(x, a, weights = c(1, 1, 2, 2, 1, 1))
#' plotBalance(d)
#' plotBalance(d, type = "ess")
#' plotBalance(list(Equal = covariate.balance(x, a), Weighted = d),
#'             type = "tradeoff")
#' @export
plotBalance <- function(x, type = c("covariates", "terms", "energy", "kernel",
                                    "ess", "max.weight", "tradeoff", "constraints"),
                        comparison = c("target", "pairwise"), reference = NULL,
                        top = NULL, connect = FALSE) {
    if (identical(type, "c") || identical(type, "co")) type <- "covariates"
    type <- match.arg(type)
    comparison <- if (type == "constraints" && missing(comparison)) "both" else match.arg(comparison)
    if (comparison == "pairwise" && type %in% c("ess", "max.weight", "tradeoff"))
        stop("Use comparison = 'target' for treatment-specific weight summaries")
    if (!is.null(reference) && (!is.numeric(reference) || length(reference) != 1L ||
        !is.finite(reference) || reference < 0))
        stop("reference must be a finite nonnegative number")
    if (!is.null(top) && (!type %in% c("covariates", "terms", "constraints") || !is.numeric(top) ||
        length(top) != 1L || !is.finite(top) || top < 1 || top != floor(top)))
        stop("top must be a positive integer for covariates, terms or constraints")
    if (!is.logical(connect) || length(connect) != 1L || is.na(connect) ||
        (connect && type != "tradeoff"))
        stop("Use connect = TRUE only for a tradeoff plot")
    entries <- balance_plot_entries(x, type, connect)
    if (type == "tradeoff") {
        p <- balance_tradeoff(entries, connect)
    } else {
        p <- balance_dots(entries, type, comparison, top)
    }
    if (!is.null(reference))
        p <- p + ggplot2::geom_vline(xintercept = reference, linetype = 2, colour = "#A33B23")
    p + ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(legend.position = "top", panel.grid.minor = ggplot2::element_blank(),
                       strip.text = ggplot2::element_text(face = "bold", colour = "#16334A"),
                       axis.text = ggplot2::element_text(colour = "#233A4E"))
}

balance_plot_entries <- function(x, type, connect) {
    is.balance <- function(z) is.list(z) && is.data.frame(z[["by.treatment"]]) &&
        is.data.frame(z[["pairwise"]]) && is.data.frame(z[["weight.diagnostics"]])
    if (inherits(x, "subgroup_fitted") || is.balance(x)) x <- list(Sample = x)
    if (!is.list(x) || !length(x) || is.null(names(x)) || anyNA(names(x)) ||
        any(!nzchar(names(x))) || anyDuplicated(names(x)))
        stop("Supply a fitted model, a covariate.balance result or a uniquely named list")
    empty <- vapply(x, is.null, logical(1))
    if (all(empty)) stop("No balance results to display")
    if (connect && any(empty)) stop("A connected sequence cannot include empty results")
    if (any(empty)) {
        warning("Omitting empty balance results for ", paste(names(x)[empty], collapse = ", "))
        x <- x[!empty]
    }
    lapply(x, function(z) {
        if (inherits(z, "subgroup_fitted"))
            z <- covariate.balance(z, score = type == "terms", energy = type == "energy",
                                   kernel = type == "kernel")
        if (!is.balance(z)) stop("Each entry must be a fitted model or covariate.balance result")
        if (type %in% c("terms", "energy", "kernel") && is.null(z[[type]]))
            stop("Request ", switch(type, terms = "score = TRUE, formula or group",
                                     energy = "energy = TRUE", kernel = "kernel = TRUE"),
                 " in covariate.balance()")
        z
    })
}

balance_plot_rows <- function(z, type, comparison) {
    if (type %in% c("ess", "max.weight")) {
        w <- z$weight.diagnostics
        if (type == "ess") {
            before <- w$n
            after <- w$ess
        } else {
            before <- ifelse(w$n > 0, 100 / w$n, NA_real_)
            after <- ifelse(w$total > 0, 100 * w$max / w$total, NA_real_)
        }
        return(data.frame(item = as.character(w$treatment), panel = "Treatment", before, after))
    }
    if (type == "constraints") {
        limits <- z[["constraints"]]
        if (is.null(limits))
            stop("Supply full-sample results for stable or entropy balancing with stored bounds")
        rows <- list()
        if (comparison != "pairwise" && !is.null(limits$by.treatment))
            rows$target <- data.frame(balance_plot_rows(limits, "covariates", "target"),
                                      tol = limits$by.treatment$tol)
        if (comparison != "target" && !is.null(limits$pairwise))
            rows$pairwise <- data.frame(balance_plot_rows(limits, "covariates", "pairwise"),
                                        tol = limits$pairwise$tol)
        if (!length(rows)) stop("No ", comparison, " bounds were specified")
        return(do.call(rbind, rows))
    }
    if (type != "covariates") z <- z[[type]]
    if (comparison == "target") {
        tab <- z$by.treatment
        label <- paste("Treatment", tab$treatment, "vs. target")
    } else {
        tab <- z$pairwise
        label <- paste(tab$first, "vs.", tab$second)
    }
    if (type == "covariates")
        return(data.frame(item = tab$variable, panel = label, before = abs(tab$smd),
                          after = abs(tab$weighted.smd)))
    data.frame(item = if (type == "terms") tab$term else label,
               panel = if (type == "terms") label else "Comparison",
               before = tab$distance, after = tab$weighted.distance)
}

balance_dots <- function(entries, type, comparison, top) {
    before <- after <- item <- stage <- value <- panel <- analysis <- NULL
    d <- do.call(rbind, lapply(names(entries), function(nm) {
        data.frame(analysis = nm, balance_plot_rows(entries[[nm]], type, comparison))
    }))
    cols <- type %in% c("covariates", "terms", "constraints")
    labels <- unique(d$item)
    if (cols) {
        largest <- vapply(split(d$after, factor(d$item, levels = labels)), function(z)
            if (all(is.na(z))) -Inf else max(z, na.rm = TRUE), numeric(1))
        labels <- labels[order(largest, decreasing = TRUE)]
        if (!is.null(top)) labels <- utils::head(labels, top)
        d <- d[d$item %in% labels, , drop = FALSE]
    }
    d$item <- factor(d$item, levels = rev(labels))
    d$panel <- factor(d$panel, levels = unique(d$panel))
    d$analysis <- factor(d$analysis, levels = names(entries))
    points <- rbind(data.frame(d, stage = "Before", value = d$before),
                    data.frame(d, stage = "After", value = d$after))
    stages <- c("Before", "After")
    if (type == "constraints") {
        points <- rbind(points, data.frame(d, stage = "Tolerance", value = d$tol))
        stages <- c(stages, "Tolerance")
    }
    points$stage <- factor(points$stage, levels = stages)
    axis <- switch(type, constraints = , covariates = "Absolute standardized mean difference",
                   terms = "Largest absolute standardized mean difference within term",
                   energy = "Energy distance", kernel = "Squared maximum mean discrepancy",
                   ess = "Sample size", max.weight = "Largest share of treatment weight (%)")
    marker <- if (type == "constraints") {
        ggplot2::geom_point(ggplot2::aes(colour = stage, shape = stage, size = stage),
                            stroke = 1, na.rm = TRUE)
    } else {
        ggplot2::geom_point(ggplot2::aes(colour = stage, shape = stage), size = 2.8,
                            stroke = 1, na.rm = TRUE)
    }
    p <- ggplot2::ggplot(points, ggplot2::aes(x = value, y = item)) +
        ggplot2::geom_segment(data = d, ggplot2::aes(x = before, xend = after, yend = item),
                               colour = "#B4C5D1", linewidth = .85, na.rm = TRUE) +
        marker +
        ggplot2::scale_colour_manual(values = c(Before = "#596D7B", After = "#006DB8", Tolerance = "#BA4718")) +
        ggplot2::scale_shape_manual(values = c(Before = 1, After = 18, Tolerance = 124)) +
        ggplot2::scale_x_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(.05, .07))) +
        ggplot2::scale_y_discrete(drop = type == "constraints") +
        ggplot2::labs(x = axis, y = if (type %in% c("ess", "max.weight")) "Treatment",
                      colour = NULL, shape = NULL)
    if (type == "constraints") {
        facets <- if (length(entries) > 1L) ~ analysis + panel else ~ panel
        p <- p + ggplot2::facet_wrap(facets, scales = "free_y") +
            ggplot2::scale_size_manual(name = NULL, values = c(Before = 2.8, After = 2.8, Tolerance = 6))
    } else if (cols && length(entries) > 1L) p <- p + ggplot2::facet_grid(analysis ~ panel)
    else if (cols) p <- p + ggplot2::facet_wrap(~ panel)
    else if (length(entries) > 1L) p <- p + ggplot2::facet_wrap(~ analysis)
    if (anyNA(points$value)) p <- p + ggplot2::labs(caption = "Undefined comparisons have no point.")
    p
}

balance_tradeoff <- function(entries, connect) {
    difference <- ess <- treatment <- analysis <- NULL
    if (connect) {
        # Stored margins can rule out incompatible designs but cannot verify patient identity.
        margins <- function(z) list(n = z$weight.diagnostics$n,
            columns = z$by.treatment[c("treatment", "variable", "mean", "sd", "target.mean")])
        ref <- margins(entries[[1L]])
        if (!all(vapply(entries, function(z) isTRUE(all.equal(margins(z), ref)), logical(1))))
            stop("A connected sequence requires a common sample, target and covariate columns")
    }
    d <- do.call(rbind, lapply(names(entries), function(nm) {
        z <- entries[[nm]]
        t <- z$by.treatment
        w <- z$weight.diagnostics
        worst <- vapply(w$treatment, function(a) {
            v <- t$weighted.smd[t$treatment == a]
            if (all(is.na(v))) NA_real_ else max(abs(v), na.rm = TRUE)
        }, numeric(1))
        data.frame(analysis = nm, treatment = as.character(w$treatment),
                   difference = unname(worst), ess = w$ess)
    }))
    if (all(is.na(d$difference))) stop("No defined standardized differences to display")
    d$analysis <- factor(d$analysis, levels = names(entries))
    d$treatment <- factor(d$treatment, levels = unique(d$treatment))
    p <- ggplot2::ggplot(d, ggplot2::aes(x = difference, y = ess)) +
        ggplot2::labs(x = "Largest absolute standardized difference from target",
                      y = "Effective sample size")
    if (connect || length(entries) == 1L) {
        if (connect) {
            if (length(entries) < 2L || anyNA(d$difference) ||
                !all(table(d$treatment, d$analysis) == 1L))
                stop("A connected sequence requires at least two results with the same treatments and defined differences")
            p <- p + ggplot2::geom_path(ggplot2::aes(colour = treatment), linewidth = .85)
        }
        p <- p + ggplot2::geom_point(ggplot2::aes(colour = treatment), size = 2.4, na.rm = TRUE) +
            ggplot2::labs(colour = "Treatment")
        n <- nlevels(d$treatment)
    } else {
        p <- p + ggplot2::geom_point(ggplot2::aes(colour = analysis), size = 3, na.rm = TRUE) +
            ggplot2::facet_wrap(~ treatment, labeller = ggplot2::labeller(
                treatment = function(x) paste("Treatment", x))) +
            ggplot2::labs(colour = NULL)
        n <- nlevels(d$analysis)
    }
    if (anyNA(d$difference)) p <- p + ggplot2::labs(caption = "Undefined comparisons have no point.")
    if (n <= 5L) p <- p + ggplot2::scale_colour_manual(
        values = c("#006DB8", "#BD482C", "#008066", "#754DA1", "#9B6800")[seq_len(n)])
    p
}
