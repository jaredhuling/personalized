# Rebuild from the package root with Rscript tools/readme-figure.R.
# Install this checkout and rsvg first. The reference rendering uses R 4.5.1,
# glmnet 4.1-10, rsvg 2.7.0 and the fonts Arial, Georgia and Menlo.

# Reuse the seeded trial and independent evaluation from the methods vignette.
# The two chunks share the fitted rule and the simulated data generator.
trial_estimates <- function() {
    if (!requireNamespace("personalized", quietly = TRUE) ||
        packageVersion("personalized") < "0.3.0") {
        stop("Install this checkout of personalized before rebuilding the overview.")
    }
    lines <- readLines("vignettes/methods.Rmd", warn = FALSE, encoding = "UTF-8")
    chunk <- function(label) {
        start <- grep(paste0("^```\\{r ", label, "[,}]"), lines)
        end <- which(seq_along(lines) > start[1] & grepl("^```[[:space:]]*$", lines))[1]
        if (length(start) != 1L || is.na(end)) {
            stop("Cannot locate the R chunk '", label, "' in vignettes/methods.Rmd.")
        }
        lines[seq.int(start + 1L, end - 1L)]
    }
    example <- new.env(parent = asNamespace("personalized"))
    code <- textConnection(c(chunk("fit-example"), chunk("subgroup-example")))
    on.exit(close(code))
    source(code, local = example)

    # The plot uses treatment 1 minus treatment 0 in both subgroups.
    # In subgroup 0, eff$subgroup.effects uses treatment 0 minus treatment 1.
    means <- example$eff$avg.outcomes[, paste("Recommended", 0:1)]
    difference <- means["Received 1", ] - means["Received 0", ]
    stopifnot(all(abs(c(-1, 1) * difference - example$eff$subgroup.effects) < 1e-7),
              all((example$est$score > 0) == example$est$rule))
    list(profiles = example$est, difference = difference,
         n.train = length(example$train$a), n.test = length(example$test$a))
}

draw_overview <- function(trial, file) {
    if (!requireNamespace("rsvg", quietly = TRUE)) {
        stop("Install rsvg to render the README overview.")
    }
    profiles <- trial$profiles
    delta <- trial$difference
    # Check the ordering assumed by the markers and labels in both plots.
    stopifnot(identical(as.numeric(profiles$rule), c(0, 1, 1)),
              delta[1] < 0, delta[2] > 0)

    sans <- "Arial, Helvetica, sans-serif"
    mono <- "Menlo, Consolas, monospace"
    serif <- "Georgia, Times New Roman, serif"
    ink <- "#0C2D6F"
    body <- "#172D43"
    quiet <- "#334D67"
    stroke <- "#BBD3EB"
    blue <- "#064EC1"
    arms <- c("#F0521F", "#0375ED")
    p <- list(band = "#0D59D7", divider = "#87DDFF", link = "#009690",
              estimates = c("#BF370C", "#0056CE"), train = "#45DAC3",
              hold = "#123E96", hatch = "#D4FEFF", table = "#C7F6EE")

    # SVG coordinates use a decimal point regardless of the R session settings.
    old <- options(OutDec = ".")
    on.exit(options(old))
    svg <- '<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="1050" viewBox="0 0 1000 1050">'
    append_svg <- function(...) svg <<- c(svg, paste0(...))
    num <- function(x) formatC(x, format = "f", digits = 2)
    round2 <- function(x) sub("-", "\u2212", num(x))
    escape <- function(x) {
        x <- gsub("&", "&amp;", x, fixed = TRUE)
        x <- gsub("<", "&lt;", x, fixed = TRUE)
        gsub(">", "&gt;", x, fixed = TRUE)
    }
    rect <- function(x, y, w, h, fill, r = 0) {
        append_svg('<rect x="', x, '" y="', y, '" width="', w, '" height="', h,
                   '" rx="', r, '" fill="', fill, '"/>')
    }
    line <- function(x, y, x2, y2, col = stroke, lw = 1.3, dash = NULL) {
        pattern <- if (is.null(dash)) "" else paste0(' stroke-dasharray="', dash, '"')
        append_svg('<line x1="', num(x), '" y1="', num(y), '" x2="', num(x2),
                   '" y2="', num(y2), '" stroke="', col, '" stroke-width="', lw,
                   '"', pattern, '/>')
    }
    point <- function(x, y, r, fill) {
        append_svg('<circle cx="', num(x), '" cy="', num(y), '" r="', r,
                   '" fill="', fill, '"/>')
    }
    marker <- function(x, y, arm) {
        if (arm == 1) {
            point(x, y, 6.5, arms[1])
        } else {
            xs <- x + c(-1, 1, 1, -1) * 6.5 * 0.91
            ys <- y + c(-1, -1, 1, 1) * 6.5 * 0.91
            coords <- paste(num(xs), num(ys), sep = ",", collapse = " ")
            append_svg('<polygon points="', coords, '" fill="', arms[2], '"/>')
        }
    }
    text <- function(x, y, label, size = 17, col = body, font = sans,
                     bold = FALSE, align = "start") {
        append_svg('<text x="', num(x), '" y="', num(y), '" font-family="', font,
                   '" font-size="', size, '" fill="', col, '" font-weight="',
                   if (bold) "bold" else "normal", '" text-anchor="', align, '">',
                   escape(label), '</text>')
    }
    tc <- function(x, y, label, ...) text(x, y, label, ..., align = "middle")
    tr <- function(x, y, label, ...) text(x, y, label, ..., align = "end")
    code <- function(x, y, label, size = 16, col = blue, bold = FALSE, align = "start") {
        text(x, y, label, size, col, mono, bold = bold, align = align)
    }
    rows <- function(x, y, labels, dy = 22, size = 17) {
        for (i in seq_along(labels)) tc(x, y + (i - 1) * dy, labels[i], size)
    }


    inputs <- function() {
        xs <- c(170, 500, 830)
        tc(xs[1], 33, "Estimation of the benefit score", 20, ink, bold = TRUE)
        rows(xs[1], 63, c("A function of patient characteristics",
                          "whose sign indicates which of two",
                          "treatments is expected to yield",
                          "a better outcome"))

        tc(xs[2], 33, "Adjustment for confounding", 20, ink, bold = TRUE)
        rows(xs[2], 63, c("Propensity scores or balancing",
                          "weights to account for differences",
                          "in measured baseline covariates",
                          "between treatment groups"))
        code(376.34, 160, "propensity.func")
        tc(538.78, 160, "or", 16, quiet)
        code(555.78, 160, "weights")

        tc(xs[3], 33, "Precision of benefit estimates", 20, ink, bold = TRUE)
        rows(xs[3], 63, c("Outcome augmentation to improve",
                          "the precision of benefit score",
                          "estimates by accounting for",
                          "differences in prognosis"))
        code(xs[3] - 37, 160, "augment.func", 16, blue, align = "middle")
        text(xs[3] + 32, 160, "(optional)", 15.5, quiet)
        for (x in c(337, 663)) line(x, 20, x, 163, stroke)
        for (x in xs) {
            line(x, 178, x, 193, p$link, 1.8)
            point(x, 178, 3.5, p$link)
        }
        line(xs[1], 193, xs[3], 193, p$link, 1.8)
        line(500, 193, 500, 209, p$link, 1.8)
    }

    fit <- function() {
        rect(56, 209, 888, 100, p$band, 7)
        code(244, 253, "fit.subgroup(x, y, trt, ...)", 19, "white", TRUE, "middle")
        tc(244, 280, "Covariates, outcome and treatment received", 16.5, "white")
        line(435, 224, 435, 294, p$divider, 1.4)
        text(459, 237, "Subgroup identification", 19.5, "white", bold = TRUE)
        text(459, 263, "Treatment recommendations based on fitted benefit scores", 17, "white")
        text(459, 286, "Subgroups defined by the recommended treatment", 17, "white")
        line(500, 309, 500, 329, p$link, 1.8)
        line(169, 329, 831, 329, p$link, 1.8)
        for (x in c(169, 500, 831)) {
            line(x, 329, x, 348, p$link, 1.8)
            append_svg('<path d="M', x - 6, ' 342 l6 6 6 -6" fill="none" stroke="', p$link,
                       '" stroke-width="1.8" stroke-linejoin="round" stroke-linecap="round"/>')
        }
    }

    scores <- function() {
        x <- c(84, 169, 254)
        y <- 445 - 29 * profiles$score
        line(42, 445, 296, 445, quiet, 1.15, "3 4")
        tr(34, 450, "0", 15, quiet)
        for (i in 1:3) {
            j <- profiles$rule[i] + 1
            line(x[i], 445, x[i], y[i], arms[j], 3.7)
            marker(x[i], y[i], j)
            tc(x[i], 500, paste("x =", sub("-", "\u2212", profiles$x[i])), 15.5, quiet)
            text(x[i] + 12, y[i] + if (j == 1) 5 else 2,
                 round2(profiles$score[i]), 15, p$estimates[j], bold = TRUE)
        }
    }

    effects <- function() {
        zero <- 529
        line(zero, 385, zero, 464, quiet, 1.1)
        tc(zero, 480, "0", 15, quiet)
        for (i in 1:2) {
            y <- 404 + 41 * (i - 1)
            text(348, y + 5, paste("Subgroup", i - 1), 16, ink)
            end <- zero + 39 * delta[i]
            line(zero, y, end, y, arms[i], 3.7)
            marker(end, y, i)
            text(end + 12 * sign(delta[i]), y + 5, round2(delta[i]), 16.5, p$estimates[i],
                 bold = TRUE, align = if (delta[i] < 0) "end" else "start")
        }
        tc(500, 500, "Treatment 1 minus treatment 0", 15, quiet)
    }

    fold <- function(x, y, w, omit) {
        rect(x, y, w, 15, if (omit) p$hold else p$train, 1.8)
        if (omit) {
            for (i in seq(0, w - 10, by = 9)) {
                line(x + 2 + i, y + 12, x + 9 + i, y + 3, p$hatch, 1.2)
            }
        }
    }

    resampling <- function() {
        for (i in 1:4) {
            for (j in 1:4) fold(714 + (j - 1) * 60, 389 + (i - 1) * 21, 55, i == j)
        }
        fold(715, 486, 20, FALSE)
        text(744, 500, "Training", 15.5, quiet)
        fold(817, 486, 20, TRUE)
        text(846, 500, "Omitted fold", 15.5, quiet)
    }

    branches <- function() {
        xs <- c(169, 500, 831)
        for (x in c(335, 665)) line(x, 364, x, 714, stroke)
        tc(xs[1], 384, "Prediction for new patients", 23.5, ink, serif)
        tc(xs[2], 384, "Evaluation of the fitted rule", 23.5, ink, serif)
        tc(xs[3], 384, "Internal validation", 23.5, ink, serif)
        rows(xs[1], 413, c("Estimated benefit scores for three",
                           "values of a baseline covariate x"), 20, 16)
        rows(xs[2], 413, c("Comparisons of mean outcomes",
                           "between treatment groups by subgroup"), 20, 16)
        rows(xs[3], 413, c("Resampling to reduce overestimation",
                           "of treatment benefit within subgroups"), 20, 16)

        append_svg("<g transform=\"translate(0 63)\">")
        scores()
        effects()
        resampling()
        append_svg("</g>")

        entry <- function(x, y, name, ...) {
            code(x, y, name, 17, blue, TRUE, "middle")
            rows(x, y + 22, c(...), 19, 16)
        }
        entry(xs[1], 602, "predict()", "Scores and treatment recommendations")
        entry(xs[1], 673, "treatment.effects()", "Conditional treatment effects,", "when available")
        entry(xs[2], 602, "subgroup.effects()", "Treatment effects within subgroups")
        entry(xs[2], 673, "policy.value()", "Mean outcome under the rule or",
              "difference in means between rules")
        entry(xs[3], 602, "crossfit.subgroup()", "Recommendations for each fold from",
              "a rule fitted on the other folds")
        entry(xs[3], 673, "validate.subgroup()", "Subgroup effects from sample splitting",
              "or bootstrap bias correction")

        line(20, 735, 980, 735, stroke)
        tc(500, 762, paste("In this simulated trial, the rule recommends treatment 1",
                           "for a positive score and treatment 0 otherwise."), 16, quiet)
        tc(500, 784, paste("The rule was fitted in a sample of", format(trial$n.train, big.mark = ","),
                           "patients and evaluated in an independent sample of",
                           format(trial$n.test, big.mark = ","), "patients."), 16, quiet)
    }

    guide <- function() {
        line(20, 710, 980, 710)
        text(22, 741, "Linear benefit scores with a lasso penalty", 20, ink, bold = TRUE)
        tr(976, 741, "Method index    ?personalized_methods", 15.5, quiet)
        append_svg('<text x="22" y="768" font-family="', sans, '" font-size="17" fill="', body, '">',
                   'In <tspan font-family="', mono, '" fill="', blue, '">fit.subgroup()</tspan>, the ',
                   '<tspan font-family="', mono, '" fill="', blue, '">loss</tspan> argument specifies ',
                   'both the loss function and the model for the benefit score.</text>')
        cols <- c(23, 215, 478, 760)
        rect(18, 782, 964, 30, p$table)
        headings <- c("Outcome", "Loss function", "Model specification", "Conditional contrast")
        for (i in seq_along(cols)) text(cols[i], 803, headings[i], 16, ink, bold = TRUE)
        example <- function(y, outcome, loss, model, contrast) {
            text(cols[1], y, outcome, 16)
            text(cols[2], y, loss, 16)
            code(cols[3], y, sprintf('loss = "%s"', model), 15.5)
            text(cols[4], y, contrast, 16)
        }
        example(830, "Continuous", "Squared error", "sq_loss_lasso", "Mean difference")
        example(857, "Binary", "Logistic", "logistic_loss_lasso", "Risk difference")
        example(884, "Count", "Poisson", "poisson_loss_lasso", "Difference in mean counts")
        example(911, "Right-censored survival", "Negative Cox partial log likelihood",
                "cox_loss_lasso", "Hazard ratio")
    }

    rect(0, 0, 1000, 1050, "white")
    inputs()
    fit()
    branches()
    append_svg('<g transform="translate(0 96)">')
    guide()
    append_svg('</g></svg>')

    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    rsvg::rsvg_png(charToRaw(enc2utf8(paste(svg, collapse = "\n"))), file, width = 2000)
}

draw_overview(trial_estimates(), "man/figures/overview.png")
