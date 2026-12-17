create.design.matrix.binary.trt.split <- function(x, pi.x, trt, method, reference.trt = NULL) {
    arms <- treatment_levels(trt)
    if (length(arms) != 2L) stop("Expected two treatments")
    if (is.null(reference.trt)) reference.trt <- arms[1L]
    if (!reference.trt %in% arms) stop("Invalid reference treatment")
    active <- as.numeric(trt != reference.trt)
    if (method == "a_learning" && reference.trt == arms[2L]) pi.x <- 1 - pi.x
    list(x = cbind(1, x), trt.multiplier = if (method == "weighting") 2 * active - 1 else active - pi.x)
}

create.design.matrix.binary.trt <- function(x, pi.x, trt, method, reference.trt = NULL) {
    d <- create.design.matrix.binary.trt.split(x, pi.x, trt, method, reference.trt)
    d$x * d$trt.multiplier
}

create.design.matrix.mult.trt <- function(x, pi.x, trt, y, reference.trt = NULL,
                                          method = c("weighting", "a_learning")) {
    if (match.arg(method) != "weighting") stop("A-learning not available for multiple treatments")
    arms <- treatment_levels(trt)
    if (is.null(reference.trt)) reference.trt <- arms[1L]
    if (!reference.trt %in% arms) stop("Invalid reference treatment")
    others <- arms[arms != reference.trt]
    # Score of the reference arm is minus the sum of the free arm scores.
    out <- do.call(cbind, lapply(others, function(a) x * ((trt == a) - (trt == reference.trt))))
    attr(out, "trt.levels") <- c(others, reference.trt)
    out
}

create.design.matrix <- function(x, pi.x, trt, y, method, reference.trt = NULL) {
    if (length(treatment_levels(trt)) == 2L)
        return(create.design.matrix.binary.trt(x, pi.x, trt, method, reference.trt))
    create.design.matrix.mult.trt(cbind(1, x), pi.x, trt, method = method, reference.trt = reference.trt)
}

create.weights <- function(pi.x, trt, method) {
    if (method == "a_learning") return(rep(1, length(trt)))
    treatment.weights(trt, pi.x)$weights
}
create.weights.binary.trt <- create.weights
create.weights.mult.trt <- create.weights
