test_that("each loss has a help topic, references and an entry in both indexes", {
    # During development read the generated Rd files. R CMD check uses the
    # installed help database and the copy of the vignette in doc/.
    root <- testthat::test_path("..", "..")
    guide <- file.path(root, "vignettes", "methods.Rmd")
    if (file.exists(file.path(root, "man", "personalized_methods.Rd"))) {
        files <- list.files(file.path(root, "man"), "^(personalized_methods|method_.*)[.]Rd$",
                            full.names = TRUE)
        docs <- lapply(files, tools::parse_Rd)
        names(docs) <- basename(files)
    } else {
        docs <- tools::Rd_db("personalized")
        guide <- system.file("doc", "methods.Rmd", package = "personalized")
    }

    fields <- function(rd, tag) {
        parts <- Filter(function(x) identical(attr(x, "Rd_tag"), tag), rd)
        unlist(parts, use.names = FALSE)
    }
    pages <- docs[startsWith(names(docs), "method_")]
    index <- unlist(docs[["personalized_methods.Rd"]], use.names = FALSE)
    topics <- tools::file_path_sans_ext(names(pages))
    aliases <- lapply(pages, fields, tag = "\\alias")
    options <- c("weighting", "a_learning", all_losses)
    expect_equal(sort(unlist(aliases, use.names = FALSE)), sort(c(topics, options)))
    expect_true(all(c(topics, options) %in% index))
    expect_true(all(vapply(pages, function(page) {
        length(fields(page, "\\references")) > 0L
    }, logical(1))))

    # A source installation without built vignettes can omit doc/.
    if (file.exists(guide)) {
        lines <- readLines(guide, warn = FALSE, encoding = "UTF-8")
        rows <- grep("^\\| \\[`", lines, value = TRUE)
        losses <- sub("^\\| \\[`([^`]+)`.*", "\\1", rows)
        sections <- sub("^.*\\]\\(#([a-z-]+)\\).*", "\\1", rows)
        expect_equal(sort(losses), sort(all_losses))
        fields <- strsplit(rows, "|", fixed = TRUE)
        arms <- trimws(vapply(fields, "[", character(1), 4L))
        methods <- trimws(vapply(fields, "[", character(1), 5L))
        options <- score.options()
        ids <- match(losses, options$id)
        expect_equal(arms, options$arms[ids])
        expect_equal(methods, ifelse(options$methods[ids] == "both", "W, A", "W"))
        expect_true(all(paste0("{#", sections, "}") %in%
                            sub("^.* ", "", grep("^## ", lines, value = TRUE))))
        for (i in seq_along(rows)) {
            page <- paste0("method_", chartr("-", "_", sections[i]), ".Rd")
            expect_true(losses[i] %in% aliases[[page]], info = losses[i])
        }
    }
})
